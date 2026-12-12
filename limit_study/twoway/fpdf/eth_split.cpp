// eth_split.cpp -- cut two sorted Ethereum state files into hash-prefix parts for fpdf (keys=<part file>).
//
//   eth_split <alice.txt> <bob.txt> <outdir> [bits=7]
//
// alice.txt is the party that sends message 1 (the smaller set), bob.txt the other one. Both files hold one
// key per line, "0x" + 64 hex digits (SHA-256 of an account state), sorted ascending, as in the authors'
// Google Drive folder. One pass over both files (a merge), memory = one part.
//
// Part p (p < 2^bits) holds the keys whose top `bits` bits equal p; because the files are sorted, every part
// is a contiguous slice of both files. Output <outdir>/part_NNN.bin:
//   8 bytes "FPDFKEYS", int64 n (common), int64 a (Alice only), int64 b (Bob only),
//   then n + a + b uint64 ids: common first, then Alice's, then Bob's (the layout fpdf.cpp uses internally).
// An id is a 64-bit hash of the first 128 bits of the key (the prefix bits are shared inside a part, so the raw
// bits would not do). <outdir>/summary.txt: per-part counts and totals.
// The program stops with an error if a file is not strictly sorted (duplicates are counted and skipped) or a
// line is not a hex key.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
using namespace std;
typedef uint64_t u64;

static inline u64 mix64(u64 z) {
  z += 0x9e3779b97f4a7c15ULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

struct Reader {
  FILE *f = nullptr;
  const char *name;
  vector<char> buf;
  size_t pos = 0, len = 0;
  bool eof = false;
  long line = 0, dups = 0;
  string cur, prev;   // current key: lowercase hex digits without "0x"
  bool have = false;
  Reader(const char *path) : name(path), buf(1 << 24) {
    f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
  }
  bool raw_line(string &out) {
    out.clear();
    for (;;) {
      if (pos == len) {
        if (eof) return !out.empty();
        len = fread(buf.data(), 1, buf.size(), f);
        pos = 0;
        if (len == 0) { eof = true; return !out.empty(); }
      }
      char *s = buf.data() + pos, *e = (char *)memchr(s, '\n', len - pos);
      if (e) { out.append(s, e - s); pos = (e - buf.data()) + 1; return true; }
      out.append(s, len - pos);
      pos = len;
    }
  }
  // next key (skips empty lines and duplicates); false at the end of the file
  bool next() {
    string s;
    for (;;) {
      if (!raw_line(s)) { have = false; return false; }
      ++line;
      while (!s.empty() && (s.back() == '\r' || s.back() == ' ' || s.back() == '\t')) s.pop_back();
      if (s.empty()) continue;
      size_t i = 0;
      if (s.size() >= 2 && s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) i = 2;
      string k;
      k.reserve(s.size() - i);
      for (; i < s.size(); ++i) {
        char c = s[i];
        if (c >= 'A' && c <= 'F') c = (char)(c - 'A' + 'a');
        if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'))) {
          fprintf(stderr, "%s line %ld: not a hex key: %.80s\n", name, line, s.c_str());
          exit(1);
        }
        k.push_back(c);
      }
      if (k.size() < 32) { fprintf(stderr, "%s line %ld: key shorter than 32 hex digits\n", name, line); exit(1); }
      if (have || !prev.empty()) {
        const int c = k.compare(prev);
        if (c == 0) { ++dups; continue; }
        if (c < 0) { fprintf(stderr, "%s line %ld: not sorted (%.20s... after %.20s...)\n", name, line, k.c_str(), prev.c_str()); exit(1); }
      }
      prev = k;
      cur = k;
      have = true;
      return true;
    }
  }
};

static u64 hexval(const string &k, size_t from, size_t cnt) {
  u64 v = 0;
  for (size_t i = from; i < from + cnt; ++i) {
    const char c = k[i];
    v = (v << 4) | (u64)(c <= '9' ? c - '0' : c - 'a' + 10);
  }
  return v;
}
static int part_of(const string &k, int bits) { return (int)(hexval(k, 0, 2) >> (8 - bits)); }
static u64 id_of(const string &k) { return mix64(hexval(k, 0, 16) ^ mix64(hexval(k, 16, 16))); }

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: eth_split <alice.txt> <bob.txt> <outdir> [bits=7]\n"); return 1; }
  int bits = 7;
  for (int i = 4; i < argc; ++i)
    if (!strncmp(argv[i], "bits=", 5)) bits = atoi(argv[i] + 5);
  if (bits < 0 || bits > 8) { fprintf(stderr, "bits must be 0..8\n"); return 1; }
  const string out = argv[3];
  const int NP = 1 << bits;
  Reader A(argv[1]), B(argv[2]);
  A.next();
  B.next();
  vector<u64> com, ao, bo;
  long tn = 0, ta = 0, tb = 0;
  FILE *sum = fopen((out + "/summary.txt").c_str(), "w");
  if (!sum) { fprintf(stderr, "cannot write %s/summary.txt\n", out.c_str()); return 1; }
  fprintf(sum, "# alice %s\n# bob %s\n# bits %d\n# part common alice_only bob_only\n", argv[1], argv[2], bits);
  auto flush = [&](int p) {
    char fn[64];
    snprintf(fn, sizeof fn, "/part_%03d.bin", p);
    FILE *f = fopen((out + fn).c_str(), "wb");
    if (!f) { fprintf(stderr, "cannot write %s%s\n", out.c_str(), fn); exit(1); }
    const int64_t h[3] = {(int64_t)com.size(), (int64_t)ao.size(), (int64_t)bo.size()};
    fwrite("FPDFKEYS", 1, 8, f);
    fwrite(h, sizeof h[0], 3, f);
    fwrite(com.data(), 8, com.size(), f);
    fwrite(ao.data(), 8, ao.size(), f);
    fwrite(bo.data(), 8, bo.size(), f);
    if (fclose(f) != 0) { fprintf(stderr, "write error %s%s\n", out.c_str(), fn); exit(1); }
    fprintf(sum, "%d %zu %zu %zu\n", p, com.size(), ao.size(), bo.size());
    fflush(sum);
    tn += (long)com.size(); ta += (long)ao.size(); tb += (long)bo.size();
    fprintf(stderr, "part %3d: common %zu, alice only %zu, bob only %zu\n", p, com.size(), ao.size(), bo.size());
    com.clear(); ao.clear(); bo.clear();
  };
  int p = 0;
  while (A.have || B.have) {
    // the smaller of the two current keys decides which part we are in
    const string *k;
    int which;   // 0 common, 1 alice only, 2 bob only
    if (A.have && B.have) {
      const int c = A.cur.compare(B.cur);
      which = c == 0 ? 0 : (c < 0 ? 1 : 2);
    } else which = A.have ? 1 : 2;
    k = (which == 2) ? &B.cur : &A.cur;
    const int q = part_of(*k, bits);
    while (p < q) flush(p++);
    const u64 id = id_of(*k);
    if (which == 0) { com.push_back(id); A.next(); B.next(); }
    else if (which == 1) { ao.push_back(id); A.next(); }
    else { bo.push_back(id); B.next(); }
  }
  while (p < NP) flush(p++);
  fprintf(sum, "# total %ld %ld %ld\n# lines %ld %ld, duplicates skipped %ld %ld\n", tn, ta, tb, A.line, B.line, A.dups, B.dups);
  fclose(sum);
  fprintf(stderr, "total: common %ld, alice only %ld, bob only %ld | |alice| %ld, |bob| %ld | duplicates %ld, %ld\n",
          tn, ta, tb, tn + ta, tn + tb, A.dups, B.dups);
  return 0;
}
