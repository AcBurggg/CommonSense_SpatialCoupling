// cf2.cpp -- coarse-to-fine (CF) two-way SetX, HONEST version of the first prototype (cfsim.cpp, not kept).
//
// What changed with respect to the prototype (see NOTES.md):
//  1. Real coarse Slepian-Wolf message. The coarse sender S sends syndromes of the bit planes of her
//     bucket counts (x_j = c_S,j mod 2^P, P <= 3), each plane an irregular binary LDPC syndrome whose
//     length is sized from the MODEL entropy of that plane. The receiver R decodes plane by plane with
//     sum-product BP (per-bucket priors = his posterior over delta_j given his own count c_R,j and the
//     planes already decoded), an OSD-0 style GF(2) clean-up of the least reliable buckets, and a 32-bit
//     hash over x. Failure -> NACK (plane mask) -> top-up rows (2 messages each, all counted).
//     Buckets whose delta is still ambiguous (e.g. +2 vs -2 when plane 2 is not sent), or |delta| > dmax,
//     are pushed to the next level ("X" symbol).
//  2. Honest parameters. Level sizes, plane lengths, fine-sketch lengths, BP noise levels, fingerprint
//     mode and termination use only quantities the parties know: shared a-priori estimates of a and b
//     (lognormal error est_sd, optional bias est_bias), bucket counts, the decoded delta pattern, the
//     receiver's refit of the unique masses (sent in the sign message), flags and model expectations.
//  3. Real message schedule (event loop, alternating senders, pipelined levels): a new level starts in
//     the first message whose sender knows a non-empty pool (delta = 0 buckets of the previous level when
//     their expected hidden uniques exceed tau_h, pushed buckets, flagged sections). Final 64-bit hashes
//     of each party's intersection; the second hash doubles as the ACK. Every message has a 32-bit header,
//     every component a 16-bit header.
//  4. Fine stage: prototype BP with the section constraint, plus (opt-in) hash-guided finish and top-ups.
//
// Build: g++ -O3 -march=native -std=c++17 -o cf2 cf2.cpp -lpthread
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>
using namespace std;
typedef uint64_t u64;
static inline u64 mix64(u64 z) {
  z += 0x9e3779b97f4a7c15ULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}
struct Rng {
  u64 s;
  u64 next() { return s = mix64(s); }
  u64 below(u64 n) { return (u64)(((__uint128_t)next() * n) >> 64); }
  double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
  double gauss() {
    double u1 = uni(), u2 = uni();
    if (u1 < 1e-300) u1 = 1e-300;
    return sqrt(-2 * log(u1)) * cos(2 * M_PI * u2);
  }
};
typedef vector<pair<int, double>> KDist;
static KDist parse_kd(const string &v) {
  KDist out;
  size_t p = 0;
  while (p < v.size()) {
    size_t c = v.find(',', p);
    string item = v.substr(p, c == string::npos ? string::npos : c - p);
    size_t col = item.find(':');
    out.push_back({atoi(item.substr(0, col).c_str()), atof(item.substr(col + 1).c_str())});
    if (c == string::npos) break;
    p = c + 1;
  }
  double t = 0;
  for (auto &x : out) t += x.second;
  for (auto &x : out) x.second /= t;
  return out;
}
static double kd_avg(const KDist &k) {
  double s = 0;
  for (auto &x : k) s += x.first * x.second;
  return s;
}
static int kd_pick(const KDist &k, double u) {
  double acc = 0;
  for (auto &x : k) { acc += x.second; if (u < acc) return x.first; }
  return k.back().first;
}

struct Params {
  long n = 100000, a = 1000, b = 1000;
  vector<double> cs = {10, 150, 3000};  // buckets per expected unique (max side), by level index (last repeats)
  // ---- coarse Slepian-Wolf code
  double cov0 = 1.10, cov1 = 1.15, cov2 = 1.6;  // plane rows per bit of MODEL entropy
  double cadd0 = 8, cadd1 = 8, cadd2 = 24;       // additive rows per plane
  KDist cmix_d = {{3, 1.0}};                      // column weights, dense planes (model entropy/bucket > 0.4)
  KDist cmix_m = {{3, 1.0}};                      // column weights, medium planes (0.15 < entropy/bucket <= 0.4)
  KDist cmix_s = {{3, 1.0}};                      // column weights, sparse planes
  double plane_min = 6;                           // a plane whose model entropy is below this (bits) is not sent
  double amb_thr = 1e-3;                          // bucket pushed if P(MAP delta) < 1 - amb_thr
  double ctop = 0.06;                             // top-up rows per NACK (fraction of the plane)
  int ctop_max = 5;
  int citers = 300, cgiveup = 60;
  int osd_cap = 2500, osd_margin = 20;
  double csq0 = 0, csq1 = 0, csq2 = 0;           // finite-length term: rows += csq * sqrt(model entropy)
  double cov0s = 1.1, csq0s = 10, cov1s = 1.3, csq1s = 3;  // sparse planes (later levels)
  int small_floor = 1;                            // upper-quantile row floor for small planes
  int ctop_geo = 1;                               // top-up k adds ctop * 2^k of the plane (recovers underestimates)
  int ovh_auto = 1;                               // fine overhead 1.6, or 1.8 when n/(ahat+bhat) > 200 (overrides ovh)
  double sf_fac = 1.8;                            // BP on tiny sparse planes needs well above 1x
  double est_m = 0.1;                             // first level: planes sized for (1+est_m) x the estimated masses
  double h_pipe = 1.0;                            // carry delta=0 buckets to the next level at once if E[hidden] > h_pipe,
                                                  // otherwise verify them with a 32-bit hash (carried only on mismatch)
  int refit = 1;                                   // R refits the unique masses after plane 0
  // ---- fine stage (prototype)
  double ovh = 1.5, ovh_last = 0;
  KDist kdist = {{3, 1.0}};
  int iters = 300;
  int dmax = 3, soft = 1;
  double margin = 3.0, eps_min = 0.002;
  int fp_max = 12, fp_extra = 12;   // a fine side with at most fp_max sections uses fingerprints
  // ---- estimates / termination
  double est_sd = 0.1, est_bias = 0.0;  // a-priori estimates ahat = a * (1+bias) * exp(sd * N(0,1)) (same for b)
  double tau_h = 0;                  // continue while E[hidden uniques in delta=0 buckets] >= tau_h
  double fpv_g = 24, fpv_t = 8;         // flag verification: fingerprint bits, per-tentative-unique hash bits
  long fpv_k = 2;                       // at most this many uniques of the verifier inside a flagged bucket
  double flag_extra = 0.3;              // prior extra uniques (each side) of a flagged section
  double x_extra = 0.5;                 // same for a pushed (X) bucket
  double c_dense = 8;                   // buckets per expected unique in a dense group (flagged / pushed buckets)
  double hid_fac = 1.0;                 // final groups: l >= hid_fac * rS * rR / tau_h (capped at hcap * |U_S|)
  long hcap = 64;
  int gen_final = 2;                    // sparse generations >= gen_final (and all dense groups) are sized to be final
  long lmin = 16;
  int max_msgs = 24;
  int skip = 0;                         // first trial index (re-run single trials)
  int conly = 0;                        // 1: only the first level's coarse code (tuning)
  int trials = 8, threads = 3, verbose = 0, dump = 0;
  u64 seed = 1;
};
static double lchoose(double n, double k) {
  if (k < 0 || k > n) return -1e300;
  return (lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)) / log(2.0);
}
static double kt_bits(const vector<long> &cnt) {
  double N = 0;
  for (long c : cnt) N += c;
  const double K = (double)cnt.size();
  double lp = 0;
  for (long c : cnt) lp += lgamma(c + 0.5) - lgamma(0.5);
  lp -= lgamma(N + K / 2) - lgamma(K / 2);
  return -lp / log(2.0) + 2;
}

// ------------------------------------------------------------------------------------------------
// Skellam-type models. delta = uR - uS, uR ~ Poisson(lr), uS ~ Poisson(ls).
static const int KU = 10;
static double pois(double lam, int k) {
  if (lam <= 0) return k == 0 ? 1.0 : 0.0;
  return exp(-lam + k * log(lam) - lgamma(k + 1.0));
}
// P(delta = d), d in [-KU, KU]
static void skel(double lr, double ls, vector<double> &pd) {
  pd.assign(2 * KU + 1, 0.0);
  for (int i = 0; i <= KU; ++i)
    for (int j = 0; j <= KU; ++j)
      if (abs(i - j) <= KU) pd[i - j + KU] += pois(lr, i) * pois(ls, j);
}
// E[uR | delta=d], E[uS | delta=d]
static void cond_u(double lr, double ls, int d, double &eR, double &eS) {
  double z = 0, sr = 0, ss = 0;
  for (int j = 0; j <= KU; ++j) {
    int i = j + d;
    if (i < 0 || i > KU) continue;
    double w = pois(lr, i) * pois(ls, j);
    z += w; sr += w * i; ss += w * j;
  }
  if (z <= 0) { eR = max(0, d); eS = max(0, -d); return; }
  eR = sr / z; eS = ss / z;
}
static double hbin(double p) { return (p <= 0 || p >= 1) ? 0 : -p * log2(p) - (1 - p) * log2(1 - p); }
// model entropy of plane p per bucket: H(delta mod 2^(p+1) | delta mod 2^p)
static double plane_entropy(double lr, double ls, int p) {
  vector<double> pd;
  skel(lr, ls, pd);
  const int m = 1 << p;
  double H = 0;
  for (int r = 0; r < m; ++r) {
    double tot = 0, p1 = 0;
    for (int d = -KU; d <= KU; ++d) {
      int dm = ((d % (2 * m)) + 2 * m) % (2 * m);
      if (dm % m != r) continue;
      tot += pd[d + KU];
      if (dm >= m) p1 += pd[d + KU];
    }
    if (tot > 0) H += tot * hbin(p1 / tot);
  }
  return H;
}

// ------------------------------------------------------------------------------------------------
// binary syndrome code (one coarse plane), possibly with top-up blocks
struct Plane {
  long nv = 0, nr = 0;
  vector<long> voff;
  vector<int> vrow;
  vector<long> coff;
  vector<int> cedge;
  vector<unsigned char> deg0;
  long nr0 = 0;
  void build_checks() {
    const long E = (long)vrow.size();
    coff.assign(nr + 1, 0);
    for (long e = 0; e < E; ++e) coff[vrow[e] + 1]++;
    for (long i = 0; i < nr; ++i) coff[i + 1] += coff[i];
    cedge.resize(E);
    vector<long> pos(coff.begin(), coff.end() - 1);
    for (long e = 0; e < E; ++e) cedge[pos[vrow[e]]++] = (int)e;
  }
};
static void build_plane(Plane &G, long nv, long nr, const KDist &kd, u64 seed) {
  G.nv = nv; G.nr = nr; G.nr0 = nr;
  G.voff.assign(nv + 1, 0);
  G.vrow.clear();
  G.deg0.assign(nv, 0);
  int tmp[256];
  // degree-2 columns form a zigzag path over a public random row permutation (no cycles, hence no
  // low-weight codewords made of degree-2 columns); at most nr-1 of them, the excess get degree 3
  vector<int> perm(nr);
  for (long i = 0; i < nr; ++i) perm[i] = (int)i;
  {
    Rng r{mix64(seed ^ 0x2121212121ULL)};
    for (long i = nr - 1; i > 0; --i) swap(perm[i], perm[r.below(i + 1)]);
  }
  long n2 = 0;
  std::unordered_set<u64> used;
  for (long j = 0; j < nv; ++j) {
    Rng r{mix64(seed ^ (u64)j * 0x9E3779B97F4A7C15ULL)};
    int k = kd_pick(kd, r.uni());
    if (k > nr) k = (int)nr;
    if (k > 255) k = 255;
    if (k == 2 && nr >= 3) {
      if (n2 < nr - 1) {
        G.vrow.push_back(perm[n2]);
        G.vrow.push_back(perm[n2 + 1]);
        ++n2;
        G.deg0[j] = 2;
        G.voff[j + 1] = (long)G.vrow.size();
        continue;
      }
      k = 3;
    }
    // no two columns of weight <= 6 with the same row set (weight-2 codewords: undetectable by BP/ML, and a
    // top-up separates them only slowly); both parties build the same public graph
    for (int attempt = 0;; ++attempt) {
      for (int t = 0; t < k; ++t) {
        int x;
        bool dup;
        do {
          x = (int)r.below(nr);
          dup = false;
          for (int u = 0; u < t; ++u) if (tmp[u] == x) dup = true;
        } while (dup);
        tmp[t] = x;
      }
      if (k > 6 || attempt >= 30) break;
      int srt[256];
      for (int t = 0; t < k; ++t) srt[t] = tmp[t];
      sort(srt, srt + k);
      u64 h = (u64)k;
      for (int t = 0; t < k; ++t) h = mix64(h ^ (u64)srt[t]);
      if (used.insert(h).second) break;
    }
    for (int t = 0; t < k; ++t) G.vrow.push_back(tmp[t]);
    G.deg0[j] = (unsigned char)k;
    G.voff[j + 1] = (long)G.vrow.size();
  }
  G.build_checks();
}
// append a top-up block of `add` rows: variable j joins (one edge) with prob min(1, deg0_j * add / nr0)
static void topup_plane(Plane &G, long add, u64 seed) {
  vector<long> nvoff(G.nv + 1, 0);
  vector<int> nvrow;
  nvrow.reserve(G.vrow.size() + G.nv);
  for (long j = 0; j < G.nv; ++j) {
    for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) nvrow.push_back(G.vrow[e]);
    Rng r{mix64(seed ^ (u64)j * 0xD1B54A32D192ED03ULL)};
    if (r.uni() < min(1.0, (double)G.deg0[j] * (double)add / (double)G.nr0)) nvrow.push_back((int)(G.nr + (long)r.below(add)));
    nvoff[j + 1] = (long)nvrow.size();
  }
  G.voff.swap(nvoff);
  G.vrow.swap(nvrow);
  G.nr += add;
  G.build_checks();
}
static void syndrome(const Plane &G, const vector<char> &x, vector<char> &s) {
  s.assign(G.nr, 0);
  for (long j = 0; j < G.nv; ++j)
    if (x[j])
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) s[G.vrow[e]] ^= 1;
}
// sum-product BP; prior[j] = ln P(0)/P(1). Returns unsat rows; hard, post filled.
static long bp_plane(const Plane &G, const vector<char> &syn, const vector<float> &prior, int iters, int giveup,
                     vector<char> &hard, vector<float> &post, int *used_iters) {
  const long E = (long)G.vrow.size();
  vector<float> v2c(E), c2v(E, 0.f), tvf(E), xb(E);
  for (long j = 0; j < G.nv; ++j)
    for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) v2c[e] = prior[j];
  hard.assign(G.nv, 0);
  post.assign(G.nv, 0.f);
  vector<char> hs(G.nr);
  long best = (long)1 << 60, unsat = 0;
  int best_it = 0, it;
  for (it = 1; it <= iters; ++it) {
    for (long e = 0; e < E; ++e) tvf[e] = tanhf(0.5f * v2c[e]);
    for (long i = 0; i < G.nr; ++i) {
      const long a0 = G.coff[i], a1 = G.coff[i + 1];
      double prod = syn[i] ? -1.0 : 1.0;
      for (long a = a0; a < a1; ++a) {
        float t = tvf[G.cedge[a]];
        if (fabsf(t) < 1e-7f) t = (t < 0 ? -1e-7f : 1e-7f);
        xb[a] = t;
        prod *= t;
      }
      for (long a = a0; a < a1; ++a) {
        double x = prod / xb[a];
        if (x > 0.9999999) x = 0.9999999;
        if (x < -0.9999999) x = -0.9999999;
        c2v[G.cedge[a]] = (float)log((1 + x) / (1 - x));
      }
    }
    std::fill(hs.begin(), hs.end(), 0);
    for (long j = 0; j < G.nv; ++j) {
      float tot = prior[j];
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) tot += c2v[e];
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) {
        float v = tot - c2v[e];
        v2c[e] = v > 30 ? 30 : (v < -30 ? -30 : v);
      }
      post[j] = tot;
      hard[j] = tot < 0;
      if (hard[j])
        for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) hs[G.vrow[e]] ^= 1;
    }
    unsat = 0;
    for (long i = 0; i < G.nr; ++i) unsat += (hs[i] != syn[i]);
    if (unsat == 0) break;
    if (unsat < best) { best = unsat; best_it = it; }
    if (it - best_it >= giveup) break;
  }
  if (used_iters) *used_iters = it;
  return unsat;
}
// OSD clean-up: the K least reliable variables are unknowns, the rest fixed to `hard`; solve over GF(2).
// For small planes (nr <= osd2_rows) the row operations are tracked, so that the remaining redundancy
// can also correct 1 or 2 wrong FIXED variables (order-2 reprocessing by signature lookup; the
// candidate with the smallest prior cost wins). Succeeds only if every row is satisfied.
static bool osd_fix(const Plane &G, const vector<char> &syn, const vector<float> &post, vector<char> &hard, int cap, int margin,
                    const vector<float> *cost = nullptr, long osd2_rows = 2048) {
  // leave enough redundancy for order-2 reprocessing on small planes (false solutions otherwise)
  if (G.nr <= osd2_rows) margin = max<int>(margin, (int)ceil(2 * log2((double)max<long>(2, G.nv)) + 24));
  long K = min<long>(cap, G.nr - margin);
  if (K <= 0) K = min<long>(G.nr / 2, cap);
  if (K <= 0) return false;
  K = min<long>(K, G.nv);
  vector<long> ord(G.nv);
  for (long j = 0; j < G.nv; ++j) ord[j] = j;
  partial_sort(ord.begin(), ord.begin() + K, ord.end(), [&](long x, long y) { return fabsf(post[x]) < fabsf(post[y]); });
  vector<int> col(G.nv, -1);
  for (long t = 0; t < K; ++t) col[ord[t]] = (int)t;
  const bool track = G.nr <= osd2_rows;
  const long NI = track ? G.nr : 0;            // identity block (row operations)
  const long RB = K + NI;                       // rhs bit position
  const int W = (int)((RB + 1 + 63) / 64);
  vector<u64> M((size_t)G.nr * W, 0);
  vector<char> r(syn);
  for (long j = 0; j < G.nv; ++j) {
    if (col[j] >= 0) {
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) M[(size_t)G.vrow[e] * W + col[j] / 64] ^= 1ULL << (col[j] % 64);
    } else if (hard[j]) {
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) r[G.vrow[e]] ^= 1;
    }
  }
  for (long i = 0; i < G.nr; ++i) {
    if (r[i]) M[(size_t)i * W + RB / 64] ^= 1ULL << (RB % 64);
    if (track) M[(size_t)i * W + (K + i) / 64] ^= 1ULL << ((K + i) % 64);
  }
  vector<long> piv(K, -1);
  long rowp = 0;
  for (long c = 0; c < K && rowp < G.nr; ++c) {
    long sel = -1;
    for (long i = rowp; i < G.nr; ++i)
      if (M[(size_t)i * W + c / 64] >> (c % 64) & 1) { sel = i; break; }
    if (sel < 0) continue;
    if (sel != rowp)
      for (int w = 0; w < W; ++w) swap(M[(size_t)sel * W + w], M[(size_t)rowp * W + w]);
    for (long i = 0; i < G.nr; ++i)
      if (i != rowp && (M[(size_t)i * W + c / 64] >> (c % 64) & 1))
        for (int w = 0; w < W; ++w) M[(size_t)i * W + w] ^= M[(size_t)rowp * W + w];
    piv[c] = rowp++;
  }
  auto rhs = [&](long i) { return (int)(M[(size_t)i * W + RB / 64] >> (RB % 64) & 1); };
  bool consistent = true;
  for (long i = rowp; i < G.nr; ++i) if (rhs(i)) { consistent = false; break; }
  vector<long> flips;
  if (!consistent) {
    if (!track) return false;
    // signatures over the redundancy rows i >= rowp: sig(v) = XOR over rows(v) of column r of the identity block
    const long Rr = G.nr - rowp;
    const int SW = (int)((Rr + 63) / 64);
    if (Rr <= 0) return false;
    const double lgF = log2((double)max<long>(2, G.nv - K));
    const int maxord = Rr >= 2 * lgF + 20 ? 2 : (Rr >= lgF + 20 ? 1 : 0);
    if (maxord == 0) return false;
    vector<u64> colsig((size_t)G.nr * SW, 0);
    for (long i = rowp; i < G.nr; ++i)
      for (long rr = 0; rr < G.nr; ++rr)
        if (M[(size_t)i * W + (K + rr) / 64] >> ((K + rr) % 64) & 1) colsig[(size_t)rr * SW + (i - rowp) / 64] |= 1ULL << ((i - rowp) % 64);
    vector<u64> tgt(SW, 0);
    for (long i = rowp; i < G.nr; ++i) if (rhs(i)) tgt[(i - rowp) / 64] |= 1ULL << ((i - rowp) % 64);
    vector<long> fixedv;
    for (long j = 0; j < G.nv; ++j) if (col[j] < 0) fixedv.push_back(j);
    const long F = (long)fixedv.size();
    vector<u64> sig((size_t)F * SW, 0);
    for (long f = 0; f < F; ++f) {
      const long j = fixedv[f];
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e)
        for (int w = 0; w < SW; ++w) sig[(size_t)f * SW + w] ^= colsig[(size_t)G.vrow[e] * SW + w];
    }
    auto cst = [&](long j) { return cost ? fabsf((*cost)[j]) : fabsf(post[j]); };
    auto eqv = [&](const u64 *x, const u64 *y) { for (int w = 0; w < SW; ++w) if (x[w] != y[w]) return false; return true; };
    double best = 1e30;
    // order 1
    for (long f = 0; f < F; ++f)
      if (eqv(&sig[(size_t)f * SW], tgt.data()) && cst(fixedv[f]) < best) { best = cst(fixedv[f]); flips = {fixedv[f]}; }
    // order 2 via hash of the first word
    if (maxord >= 2) {
      std::multimap<u64, long> hm;
      for (long f = 0; f < F; ++f) hm.insert({sig[(size_t)f * SW], f});
      vector<u64> need(SW);
      for (long f = 0; f < F; ++f) {
        for (int w = 0; w < SW; ++w) need[w] = sig[(size_t)f * SW + w] ^ tgt[w];
        auto rg = hm.equal_range(need[0]);
        for (auto it = rg.first; it != rg.second; ++it) {
          long g = it->second;
          if (g <= f) continue;
          if (!eqv(&sig[(size_t)g * SW], need.data())) continue;
          double c2 = cst(fixedv[f]) + cst(fixedv[g]);
          if (c2 < best) { best = c2; flips = {fixedv[f], fixedv[g]}; }
        }
      }
    }
    if (flips.empty()) return false;
    // apply the flips to the rhs (r changes by the flipped columns), then solve as before
    for (long v : flips) {
      hard[v] ^= 1;
      for (long i = 0; i < G.nr; ++i) {
        int bsum = 0;
        for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) bsum ^= (int)(M[(size_t)i * W + (K + G.vrow[e]) / 64] >> ((K + G.vrow[e]) % 64) & 1);
        if (bsum) M[(size_t)i * W + RB / 64] ^= 1ULL << (RB % 64);
      }
    }
    for (long i = rowp; i < G.nr; ++i) if (rhs(i)) return false;
  }
  // free (non-pivot) unknowns: the solution is not unique -> no decision (a NACK asks for more rows)
  for (long c = 0; c < K; ++c) if (piv[c] < 0) return false;
  vector<char> x(K, 0);
  for (long c = 0; c < K; ++c) {
    if (piv[c] < 0) continue;
    const long i = piv[c];
    int v = rhs(i);
    for (long c2 = 0; c2 < K; ++c2)
      if (c2 != c && piv[c2] < 0 && (M[(size_t)i * W + c2 / 64] >> (c2 % 64) & 1)) v ^= x[c2];
    x[c] = (char)v;
  }
  for (long t = 0; t < K; ++t) hard[ord[t]] = x[t];
  vector<char> s;
  syndrome(G, hard, s);
  for (long i = 0; i < G.nr; ++i) if (s[i] != syn[i]) return false;
  return true;
}
// Small planes (nr <= 256): exhaustive minimum-cost search of a flip set e of weight <= 4 relative to the
// prior hard decision, H e = syn + H x_prior, by meet-in-the-middle over single columns and pairs.
// Cost = sum of |prior LLR| of the flipped variables. Used when BP and OSD both fail.
static bool mitm_fix(const Plane &G, const vector<char> &syn, const vector<float> &prior, vector<char> &hard) {
  if (G.nr > 256 || G.nv > 200000) return false;
  typedef array<u64, 4> Sig;
  vector<Sig> col(G.nv);
  for (long j = 0; j < G.nv; ++j) {
    col[j] = {0, 0, 0, 0};
    for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) col[j][G.vrow[e] / 64] ^= 1ULL << (G.vrow[e] % 64);
  }
  Sig tgt = {0, 0, 0, 0};
  for (long i = 0; i < G.nr; ++i) if (syn[i]) tgt[i / 64] ^= 1ULL << (i % 64);
  vector<char> x0(G.nv);
  for (long j = 0; j < G.nv; ++j) {
    x0[j] = prior[j] < 0;
    if (x0[j]) for (int w = 0; w < 4; ++w) tgt[w] ^= col[j][w];
  }
  auto cst = [&](long j) { return (double)fabsf(prior[j]); };
  auto hsig = [](const Sig &s) { return mix64(s[0] ^ mix64(s[1] ^ mix64(s[2] ^ mix64(s[3])))); };
  auto zero = [](const Sig &s) { return !(s[0] | s[1] | s[2] | s[3]); };
  double best = 1e30;
  vector<long> bestset;
  if (zero(tgt)) { best = 0; }
  auto lcomb = [](double nn, double k) { return (lgamma(nn + 1) - lgamma(k + 1) - lgamma(nn - k + 1)) / log(2.0); };
  // candidate pool: the cheapest variables (flips are rare and cost |prior|), at most 3000
  vector<long> cand(G.nv);
  for (long j = 0; j < G.nv; ++j) cand[j] = j;
  const long C = min<long>(G.nv, 3000);
  partial_sort(cand.begin(), cand.begin() + C, cand.end(), [&](long p, long q) { return cst(p) < cst(q); });
  cand.resize(C);
  std::unordered_multimap<u64, long> single;
  for (long a = 0; a < C; ++a) single.insert({hsig(col[cand[a]]), a});
  auto xr = [](const Sig &p, const Sig &q) { Sig r; for (int w = 0; w < 4; ++w) r[w] = p[w] ^ q[w]; return r; };
  const double safe = (double)G.nr - 20;  // log2 of the number of candidate sets must stay below nr - 20
  if (lcomb((double)C, 1) > safe) return false;
  const bool w2 = lcomb((double)C, 2) <= safe;
  // weight 1 and 2
  for (long a = 0; a < C; ++a) {
    Sig need = xr(tgt, col[cand[a]]);
    if (zero(need) && cst(cand[a]) < best) { best = cst(cand[a]); bestset = {cand[a]}; }
    if (!w2) continue;
    auto rg = single.equal_range(hsig(need));
    for (auto it = rg.first; it != rg.second; ++it) {
      long b = it->second;
      if (b <= a || col[cand[b]] != need) continue;
      double c2 = cst(cand[a]) + cst(cand[b]);
      if (c2 < best) { best = c2; bestset = {cand[a], cand[b]}; }
    }
  }
  // weight 3 and 4 over the cheapest C2 candidates: sorted table of all pairs
  long C2 = min<long>(C, 2000);
  while (C2 > 4 && lcomb((double)C2, 3) > safe) C2 = C2 * 3 / 4;
  const bool w4 = lcomb((double)C2, 4) <= safe;
  if (C2 <= 4 || !w2) { if (best >= 1e30) return false; hard = x0; for (long j : bestset) hard[j] ^= 1; return true; }
  struct PE { u64 h; int a, b; };
  vector<PE> pt;
  pt.reserve((size_t)C2 * (C2 - 1) / 2);
  for (long a = 0; a < C2; ++a)
    for (long b = a + 1; b < C2; ++b) pt.push_back({hsig(xr(col[cand[a]], col[cand[b]])), (int)a, (int)b});
  sort(pt.begin(), pt.end(), [](const PE &x, const PE &y) { return x.h < y.h; });
  auto range = [&](u64 h) {
    auto lo = lower_bound(pt.begin(), pt.end(), h, [](const PE &x, u64 v) { return x.h < v; });
    auto hi = lo;
    while (hi != pt.end() && hi->h == h) ++hi;
    return make_pair(lo, hi);
  };
  for (long a = 0; a < C2; ++a) {
    Sig need = xr(tgt, col[cand[a]]);
    auto rg = range(hsig(need));
    for (auto it = rg.first; it != rg.second; ++it) {
      int b = it->a, c = it->b;
      if (b <= a) continue;  // canonical a < b < c
      double c3 = cst(cand[a]) + cst(cand[b]) + cst(cand[c]);
      if (c3 < best && xr(col[cand[b]], col[cand[c]]) == need) { best = c3; bestset = {cand[a], cand[b], cand[c]}; }
    }
  }
  if (w4)
    for (const PE &q : pt) {
      Sig need2 = xr(tgt, xr(col[cand[q.a]], col[cand[q.b]]));
      auto rg = range(hsig(need2));
      for (auto it = rg.first; it != rg.second; ++it) {
        if (it->a <= q.b) continue;  // canonical a < b < c < d
        double c4 = cst(cand[q.a]) + cst(cand[q.b]) + cst(cand[it->a]) + cst(cand[it->b]);
        if (c4 < best && xr(col[cand[it->a]], col[cand[it->b]]) == need2) {
          best = c4;
          bestset = {cand[q.a], cand[q.b], cand[it->a], cand[it->b]};
        }
      }
    }
  if (best >= 1e30) return false;
  hard = x0;
  for (long j : bestset) hard[j] ^= 1;
  return true;
}

// ------------------------------------------------------------------------------------------------
// fine stage (prototype's, with model-based noise level)
struct FineOut {
  long sections = 0, vars = 0, rows = 0, truth_ones = 0;
  long wrong_unflagged = 0, flagged = 0, flagged_bad = 0, unsat = 0;
  int iters = 0;
  double info_bits = 0;
};
static FineOut fine_stage(const Params &P, const vector<long> &vars, const vector<u64> &vid, const vector<int> &soff,
                          const vector<int> &scnt, const vector<char> &truth, const vector<u64> &noise_ids,
                          const vector<char> &sec_noise, bool fingerprint, double ovh, u64 stage_seed, double w0,
                          double exp_noise, vector<char> &decided, vector<char> &flag) {
  FineOut O;
  const long nv = (long)vars.size();
  const int ns = (int)scnt.size();
  O.sections = ns; O.vars = nv;
  decided.assign(nv, 0);
  flag.assign(ns, 0);
  if (ns == 0) return O;
  double info = 0;
  for (int s = 0; s < ns; ++s) {
    if (scnt[s] > soff[s + 1] - soff[s]) { fprintf(stderr, "BUG: section %d count %d > size %d\n", s, scnt[s], soff[s + 1] - soff[s]); exit(3); }
    if (scnt[s] > 0) info += lchoose(soff[s + 1] - soff[s], scnt[s]);
  }
  O.info_bits = info;
  if (fingerprint) {
    int mmax = 1;
    for (int s = 0; s < ns; ++s) mmax = max(mmax, soff[s + 1] - soff[s]);
    const int g = (int)ceil(log2((double)mmax)) + P.fp_extra;
    Rng r{mix64(stage_seed ^ 0xF1F1F1F1ULL)};
    long used = 0;
    for (int s = 0; s < ns; ++s) {
      const int i0 = soff[s], m = soff[s + 1] - soff[s];
      if (scnt[s] == 0) continue;
      ++used;
      int ones = 0, which = -1;
      for (int i = 0; i < m; ++i) if (truth[i0 + i]) { ++ones; which = i0 + i; O.truth_ones++; }
      const bool clean = (scnt[s] == 1 && ones == 1 && !sec_noise[s]);
      if (clean) {
        if (r.uni() < (double)(m - 1) / pow(2.0, g)) { flag[s] = 1; O.flagged++; }
        else decided[which] = 1;
      } else {
        if (r.uni() < (double)m / pow(2.0, g)) {
          int w = i0 + (int)r.below(m);
          decided[w] = 1;
          if (!truth[w] || ones != 1 || sec_noise[s]) O.wrong_unflagged++;
        } else { flag[s] = 1; O.flagged++; if (ones != scnt[s] || sec_noise[s]) O.flagged_bad++; }
      }
    }
    O.rows = used * g;
    return O;
  }
  const long l = (long)ceil(ovh * info) + 16;
  O.rows = l;
  double kavg = kd_avg(P.kdist);
  auto rows_of = [&](u64 e, vector<int> &out) {
    Rng r{mix64(e * 0xD1B54A32D192ED03ULL + stage_seed * 31 + 7)};
    int k = kd_pick(P.kdist, Rng{mix64(e * 0x9E3779B97F4A7C15ULL + stage_seed)}.uni());
    if (k > l) k = (int)l;
    out.clear();
    while ((int)out.size() < k) {
      int x = (int)r.below(l);
      if (find(out.begin(), out.end(), x) == out.end()) out.push_back(x);
    }
  };
  vector<long> voff(nv + 1, 0);
  vector<int> vrow, tmp;
  vector<char> syn(l, 0);
  for (long i = 0; i < nv; ++i) {
    rows_of(vid[i], tmp);
    for (int x : tmp) vrow.push_back(x);
    voff[i + 1] = (long)vrow.size();
    if (truth[i]) { for (int x : tmp) syn[x] ^= 1; O.truth_ones++; }
  }
  for (u64 e : noise_ids) { rows_of(e, tmp); for (int x : tmp) syn[x] ^= 1; }
  const long E = (long)vrow.size();
  vector<long> coff(l + 1, 0);
  for (long e = 0; e < E; ++e) coff[vrow[e] + 1]++;
  for (long i = 0; i < l; ++i) coff[i + 1] += coff[i];
  vector<int> cedge(E);
  {
    vector<long> pos(coff.begin(), coff.end() - 1);
    for (long e = 0; e < E; ++e) cedge[pos[vrow[e]]++] = (int)e;
  }
  double eps = max(P.eps_min, min(0.25, exp_noise * kavg / (double)l));
  const double att = 1.0 - 2.0 * eps;
  vector<float> v2c(E), c2v(E, 0.f);
  vector<double> tv(E);
  vector<double> Lc(nv, 0.0), S(nv, 0.0), rho(nv, 1.0);
  auto section_pass = [&]() {
    for (int s = 0; s < ns; ++s) {
      const int i0 = soff[s], m = soff[s + 1] - soff[s], dl = scnt[s];
      const int K = dl + 1;
      const double w = P.soft ? w0 / max(1, m - dl) : 0.0;
      double mx = 0;
      for (int i = 0; i < m; ++i) mx = max(mx, rho[i0 + i]);
      if (mx <= 0) mx = 1;
      static thread_local vector<double> r, pre, suf;
      r.resize(m);
      for (int i = 0; i < m; ++i) r[i] = rho[i0 + i] / mx;
      pre.assign((size_t)(m + 1) * (K + 1), 0.0);
      suf.assign((size_t)(m + 1) * (K + 1), 0.0);
      pre[0] = 1.0;
      for (int i = 0; i < m; ++i)
        for (int k = 0; k <= K; ++k)
          pre[(size_t)(i + 1) * (K + 1) + k] = pre[(size_t)i * (K + 1) + k] + (k ? r[i] * pre[(size_t)i * (K + 1) + k - 1] : 0.0);
      suf[(size_t)m * (K + 1)] = 1.0;
      for (int i = m - 1; i >= 0; --i)
        for (int k = 0; k <= K; ++k)
          suf[(size_t)i * (K + 1) + k] = suf[(size_t)(i + 1) * (K + 1) + k] + (k ? r[i] * suf[(size_t)(i + 1) * (K + 1) + k - 1] : 0.0);
      for (int i = 0; i < m; ++i) {
        double Ek[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        for (int k = 0; k <= K; ++k) {
          double acc = 0;
          for (int j = 0; j <= k; ++j) acc += pre[(size_t)i * (K + 1) + j] * suf[(size_t)(i + 1) * (K + 1) + k - j];
          Ek[k] = acc;
        }
        double num = (dl >= 1 ? Ek[dl - 1] : 0.0) + w * mx * Ek[dl];
        double den = Ek[dl] + w * mx * Ek[dl + 1];
        double ratio = (num > 0 ? num : 1e-300) / (mx * (den > 0 ? den : 1e-300));
        double Sv = -log(ratio);
        S[i0 + i] = Sv > 40 ? 40 : (Sv < -40 ? -40 : Sv);
      }
    }
  };
  section_pass();
  for (long i = 0; i < nv; ++i)
    for (long e = voff[i]; e < voff[i + 1]; ++e) v2c[e] = (float)S[i];
  vector<char> hs(l);
  long best_unsat = (long)1 << 60;
  int stable = 0;
  for (int it = 1; it <= P.iters; ++it) {
    for (long i = 0; i < l; ++i) {
      double prod = att * (syn[i] ? -1.0 : 1.0);
      for (long a = coff[i]; a < coff[i + 1]; ++a) {
        int e = cedge[a];
        double t = tanh(0.5 * (double)v2c[e]);
        if (fabs(t) < 1e-9) t = (t < 0 ? -1e-9 : 1e-9);
        tv[e] = t;
        prod *= t;
      }
      for (long a = coff[i]; a < coff[i + 1]; ++a) {
        int e = cedge[a];
        double x = prod / tv[e];
        if (x > 0.999999999) x = 0.999999999;
        if (x < -0.999999999) x = -0.999999999;
        c2v[e] = (float)(log1p(x) - log1p(-x));
      }
    }
    for (long i = 0; i < nv; ++i) {
      double t = 0;
      for (long e = voff[i]; e < voff[i + 1]; ++e) t += c2v[e];
      Lc[i] = t;
      double tt = max(-30.0, min(30.0, t));
      rho[i] = exp(-tt);
    }
    section_pass();
    std::fill(hs.begin(), hs.end(), 0);
    for (long i = 0; i < nv; ++i) {
      const double tot = S[i] + Lc[i];
      for (long e = voff[i]; e < voff[i + 1]; ++e) {
        double v = tot - c2v[e];
        v2c[e] = (float)(v > 35 ? 35 : (v < -35 ? -35 : v));
      }
      decided[i] = tot < 0;
      if (decided[i]) for (long e = voff[i]; e < voff[i + 1]; ++e) hs[vrow[e]] ^= 1;
    }
    long unsat = 0;
    for (long i = 0; i < l; ++i) unsat += (hs[i] != syn[i]);
    O.iters = it;
    O.unsat = unsat;
    if (unsat == 0) break;
    if (unsat < best_unsat) { best_unsat = unsat; stable = 0; }
    else if (++stable >= 25) break;
  }
  vector<char> bad_row(l, 0);
  for (long i = 0; i < l; ++i) bad_row[i] = (hs[i] != syn[i]);
  for (int s = 0; s < ns; ++s) {
    const int i0 = soff[s], m = soff[s + 1] - soff[s];
    int cnt = 0;
    double minabs = 1e9;
    bool touch = false, wrong = false;
    for (int i = 0; i < m; ++i) {
      cnt += decided[i0 + i];
      minabs = min(minabs, fabs(S[i0 + i] + Lc[i0 + i]));
      if (decided[i0 + i] != truth[i0 + i]) wrong = true;
      for (long e = voff[i0 + i]; e < voff[i0 + i + 1]; ++e)
        if (bad_row[vrow[e]] && decided[i0 + i]) touch = true;
    }
    if (sec_noise[s]) wrong = true;  // a foreign unique inside: committing this section would lose it
    bool fl = (cnt != scnt[s]) || (minabs < P.margin) || touch;
    flag[s] = fl;
    if (fl) { O.flagged++; if (wrong) O.flagged_bad++; }
    else if (wrong) O.wrong_unflagged++;
  }
  return O;
}

// ------------------------------------------------------------------------------------------------
// one trial
struct LvStat {
  int id = 0, S = 0, t0 = 0, ngrp = 0;
  long l = 0, ls = 0, ld = 0, UA = 0, UB = 0, trueA = 0, trueB = 0;
  double rA = 0, rB = 0;
  int planes = 0, nacks = 0;
  double coarse_bits = 0, coarse_Hemp = 0, coarse_Hmodel = 0;
  double plane_bits[3] = {0, 0, 0}, plane_Hm[3] = {0, 0, 0};
  int plane_fail_bp[3] = {0, 0, 0}, plane_osd[3] = {0, 0, 0};
  double sign_bits = 0, fineS_bits = 0, fineR_bits = 0, flag_bits = 0;
  long pushed = 0, zeros = 0, dh_wrong = 0;
  double hidden_exp = 0, zhash_bits = 0, vbits = 0;
  long hidden_true = 0, zfail = 0, nver = 0, vfail = 0;
  FineOut fS, fR;
};
struct Result {
  bool ok = false, detected = false, silent = false, timeout = false, coarse_abort = false;
  int msgs = 0, levels = 0, hashes = 0;
  double bits = 0, hash_bits = 0;
  long leftA = 0, leftB = 0, wrongA = 0, wrongB = 0;
  double ahat = 0, bhat = 0, secs = 0;
  vector<LvStat> lv;
};

struct Group {
  int type = 0;            // 0 sparse (carry-over delta = 0 buckets), 1 dense (flagged / pushed buckets)
  int gen = 0;             // sparse generation (0 = first level)
  long b0 = 0, l = 0;      // bucket range
  double rS = 0, rR = 0;   // public expected uniques at creation
  long US = 0, UR = 0;     // element counts (US is in the coarse header)
  double qR = 0, lS = 0;   // R's prior parameters (refit after plane 0, sent with the signs)
};
struct Level {
  int id = 0, S = 0;
  long l = 0;
  u64 seed = 0;
  vector<Group> grp;
  vector<int> bg;                 // bucket -> group
  vector<long> boff, bmem;        // CSR: bucket -> members
  vector<int> cS, cR;
  long US = 0, UR = 0;
  int P = 0;
  vector<Plane> G;
  vector<vector<char>> syn, xb;
  vector<double> Hm;
  int planes_done = 0;
  vector<vector<double>> tab;     // per group: P(delta | c_R) tables
  vector<int> cmaxg;
  vector<int> dh;
  vector<char> X;
  int state = 0;  // 0 sent, 1 NACK pending (R), 2 top-up pending (S), 3 known, 4 signs sent, 5 S-fine sent, 6 done
  int tk = 0, ts = 0, tf = 0, attempts = 0, nack_mask = 0;
  vector<char> pooled;            // 0 no, 1 sparse carry-over, 2 dense
  vector<double> pA, pB;
  vector<char> pendS, pendR;
  vector<char> zh, zfail;         // per group: delta=0 buckets verified by hash / hash mismatch
  map<long, vector<long>> tS, tR; // flagged buckets of S's / R's decoder and their tentative uniques
  vector<long> failS, failR;      // flagged buckets whose verification failed (pooled when announced)
  vector<double> zhid;            // per group: expected hidden uniques in its delta=0 buckets
  double flbS = 0, flbR = 0;
  int stat = -1;
};

static Result run_trial(const Params &P, u64 seed) {
  auto t_start = chrono::steady_clock::now();
  const long n = P.n, a = P.a, b = P.b, N = n + a + b;
  auto inX = [&](int X, long e) { return X == 0 ? (e < n + a) : (e < n || e >= n + a); };
  auto uniqX = [&](int X, long e) { return X == 0 ? (e >= n && e < n + a) : (e >= n + a); };
  vector<u64> id(N);
  {
    Rng r{mix64(seed)};
    for (long e = 0; e < N; ++e) id[e] = r.next();
  }
  Result R;
  {
    Rng r{mix64(seed ^ 0xE57E57E5ULL)};
    R.ahat = max(1.0, a * (1 + P.est_bias) * exp(P.est_sd * r.gauss()));
    R.bhat = max(1.0, b * (1 + P.est_bias) * exp(P.est_sd * r.gauss()));
  }
  vector<char> com[2] = {vector<char>(N, 0), vector<char>(N, 0)};
  int ver[2] = {0, 0};
  vector<int> loc(N, -1), locb(N, -1);
  vector<Level> lv;
  lv.reserve(64);
  bool first = true;
  int sparse_gen = 0;
  int hash_sent_ver[2] = {-1, -1};
  bool hash_recv[2] = {false, false};
  int hash_recv_ver[2] = {-1, -1};
  bool finished = false;

  // P(delta = d | c_R = m) for one group: uR ~ Bin(m, qR), uS ~ Poisson(lS)
  auto make_tab = [&](Level &L, int g) {
    const Group &Gr = L.grp[g];
    const int cmax = L.cmaxg[g];
    vector<double> &T = L.tab[g];
    T.assign((size_t)(cmax + 1) * (2 * KU + 1), 0.0);
    vector<double> ps(KU + 1);
    for (int k = 0; k <= KU; ++k) ps[k] = pois(Gr.lS, k);
    const double q = min(max(Gr.qR, 0.0), 1 - 1e-12);
    for (int m = 0; m <= cmax; ++m) {
      double *t = &T[(size_t)m * (2 * KU + 1)];
      for (int i = 0; i <= min(m, KU); ++i) {
        double pr = exp(lgamma(m + 1.0) - lgamma(i + 1.0) - lgamma(m - i + 1.0) + (i ? i * log(max(q, 1e-300)) : 0) +
                        (m - i ? (m - i) * log1p(-q) : 0));
        for (int j = 0; j <= KU; ++j)
          if (abs(i - j) <= KU) t[i - j + KU] += pr * ps[j];
      }
    }
  };
  // E[uR], E[uS] given delta = d and c_R = m in group g (public once qR, lS are public)
  auto cond_u2 = [&](const Level &L, int g, int m, int d, double &eR, double &eS) {
    const Group &Gr = L.grp[g];
    const double q = min(max(Gr.qR, 0.0), 1 - 1e-12);
    double z = 0, sr = 0, ss = 0;
    for (int i = 0; i <= min(m, KU); ++i) {
      int j = i - d;
      if (j < 0 || j > KU) continue;
      double w = exp(lgamma(m + 1.0) - lgamma(i + 1.0) - lgamma(m - i + 1.0) + (i ? i * log(max(q, 1e-300)) : 0) +
                     (m - i ? (m - i) * log1p(-q) : 0)) * pois(Gr.lS, j);
      z += w; sr += w * i; ss += w * j;
    }
    if (z <= 0) { eR = max(0, d); eS = max(0, -d); return; }
    eR = sr / z; eS = ss / z;
  };

  // ---- R's coarse decoding from plane planes_done on; true if every plane decoded and the hash matches
  auto coarse_decode = [&](Level &L, LvStat &st) -> bool {
    const long l = L.l;
    auto allowed = [&](long j, int d, int p) {
      int x = L.cR[j] - d;
      if (x < 0) return false;
      for (int q = 0; q < p; ++q) if (((x >> q) & 1) != L.xb[q][j]) return false;
      return true;
    };
    for (int p = L.planes_done; p < L.P; ++p) {
      vector<float> prior(l);
      for (long j = 0; j < l; ++j) {
        const double *T = &L.tab[L.bg[j]][(size_t)L.cR[j] * (2 * KU + 1)];
        double p0 = 1e-300, p1 = 1e-300;
        for (int d = -KU; d <= KU; ++d) {
          if (T[d + KU] <= 0 || !allowed(j, d, p)) continue;
          if (((L.cR[j] - d) >> p) & 1) p1 += T[d + KU]; else p0 += T[d + KU];
        }
        double v = log(p0 / p1);
        prior[j] = (float)(v > 30 ? 30 : (v < -30 ? -30 : v));
      }
      vector<char> hard;
      vector<float> post;
      int its = 0;
      long uns = bp_plane(L.G[p], L.syn[p], prior, P.citers, P.cgiveup, hard, post, &its);
      long uns_bp = uns;
      if (uns > 0) {
        st.plane_fail_bp[p]++;
        // small planes: exact min-cost search by prior first (BP's posteriors are unreliable after a failure);
        // then OSD on BP's posteriors, then OSD on the priors
        vector<char> h2 = hard, h3(l);
        if (mitm_fix(L.G[p], L.syn[p], prior, h3)) { st.plane_osd[p]++; uns = 0; hard = h3; }
        else if (osd_fix(L.G[p], L.syn[p], post, h2, P.osd_cap, P.osd_margin)) { st.plane_osd[p]++; uns = 0; hard = h2; }
        else {
          for (long j = 0; j < l; ++j) h3[j] = prior[j] < 0;
          if (osd_fix(L.G[p], L.syn[p], prior, h3, P.osd_cap, P.osd_margin, &prior)) { st.plane_osd[p]++; uns = 0; hard = h3; }
        }
      }
      if (P.verbose >= 2) {
        long wrong = 0, er = 0, pw = 0;
        for (long j = 0; j < l; ++j) {
          wrong += (hard[j] != ((L.cS[j] >> p) & 1));
          if (fabsf(prior[j]) < 1) er++;
          else if ((prior[j] < 0) != ((L.cS[j] >> p) & 1)) pw++;
        }
        fprintf(stderr, "    coarse L%d plane %d rows %ld iters %d unsat_bp %ld after_osd %ld wrong %ld | erasures %ld prior-wrong %ld\n", L.id, p,
                L.G[p].nr, its, uns_bp, uns, wrong, er, pw);
        if (uns == 0 && wrong > 0 && wrong <= 4)
          for (long j = 0; j < l; ++j)
            if (hard[j] != ((L.cS[j] >> p) & 1)) {
              fprintf(stderr, "      wrong var %ld prior %.2f post %.2f rows:", j, prior[j], post.empty() ? 0.f : post[j]);
              for (long e = L.G[p].voff[j]; e < L.G[p].voff[j + 1]; ++e) fprintf(stderr, " %d", L.G[p].vrow[e]);
              fprintf(stderr, "\n");
            }
      }
      if (uns > 0) { L.nack_mask = 1 << p; return false; }
      L.xb[p] = hard;
      L.planes_done = p + 1;
      if (p == 0 && P.refit) {
        // per group: D = UR - US exact (US in the header); #odd from plane 0 -> refit the unique masses
        for (size_t g = 0; g < L.grp.size(); ++g) {
          Group &Gr = L.grp[g];
          if (Gr.l < 32) continue;
          long nodd = 0;
          for (long j = Gr.b0; j < Gr.b0 + Gr.l; ++j) nodd += ((L.cR[j] ^ hard[j]) & 1);
          const double D = (double)(Gr.UR - Gr.US);
          auto odd_of = [&](double muS) {
            double muR = muS + D, qR = Gr.UR > 0 ? max(0.0, muR) / Gr.UR : 0, lS = muS / Gr.l, s = 0;
            for (long j = Gr.b0; j < Gr.b0 + Gr.l; ++j) s += 0.5 * (1 - exp(-2 * (L.cR[j] * qR + lS)));
            return s;
          };
          double lo = max(0.0, -D), hi = lo + 4.0 * Gr.l + 10;
          if (odd_of(lo) >= nodd) hi = lo;
          for (int it = 0; it < 60 && hi - lo > 1e-6 * (1 + hi); ++it) {
            double mid = 0.5 * (lo + hi);
            if (odd_of(mid) < nodd) lo = mid; else hi = mid;
          }
          double muS = 0.5 * (lo + hi), muR = max(0.0, muS + D);
          Gr.qR = Gr.UR > 0 ? muR / Gr.UR : 0;
          Gr.lS = muS / Gr.l;
          make_tab(L, (int)g);
        }
      }
    }
    L.dh.assign(l, 0);
    L.X.assign(l, 0);
    for (long j = 0; j < l; ++j) {
      const double *T = &L.tab[L.bg[j]][(size_t)L.cR[j] * (2 * KU + 1)];
      double tot = 0, best = -1;
      int bd = 0;
      for (int d = -KU; d <= KU; ++d) {
        if (T[d + KU] <= 0 || !allowed(j, d, L.P)) continue;
        tot += T[d + KU];
        if (T[d + KU] > best) { best = T[d + KU]; bd = d; }
      }
      L.dh[j] = bd;
      if (tot <= 0 || best < (1 - P.amb_thr) * tot || abs(bd) > P.dmax) L.X[j] = 1;
    }
    for (long j = 0; j < l; ++j) {  // 32-bit hash over x mod 2^P, emulated as equality
      int xv = 0;
      for (int q = 0; q < L.P; ++q) xv |= L.xb[q][j] << q;
      if (xv != (L.cS[j] & ((1 << L.P) - 1))) { L.nack_mask = (1 << L.P) - 1; return false; }
    }
    return true;
  };

  // ---- create a level at time tt, sender X, over the pool (or everything for the first level)
  auto create_level = [&](int X, int tt) -> double {
    Level L;
    L.id = (int)lv.size();
    L.S = X;
    L.seed = mix64(seed * 1315423911ULL + (u64)L.id * 2654435761ULL + 99);
    // groups and their members
    vector<long> memg[2];
    double rA[2] = {0, 0}, rB[2] = {0, 0};
    if (first) {
      for (long e = 0; e < N; ++e) memg[0].push_back(e);
      rA[0] = R.ahat; rB[0] = R.bhat;
    } else {
      for (auto &Q : lv)
        for (long j = 0; j < Q.l; ++j)
          if (Q.pooled[j]) { rA[Q.pooled[j] - 1] += Q.pA[j]; rB[Q.pooled[j] - 1] += Q.pB[j]; }
      for (long e = 0; e < N; ++e) {
        if (loc[e] < 0) continue;
        const int ty = lv[loc[e]].pooled[locb[e]];
        if (ty) memg[ty - 1].push_back(e);
      }
      for (auto &Q : lv) std::fill(Q.pooled.begin(), Q.pooled.end(), 0);
    }
    long b0 = 0;
    for (int ty = 0; ty < 2; ++ty) {
      if (memg[ty].empty()) continue;
      Group Gr;
      Gr.type = ty;
      Gr.rS = X == 0 ? rA[ty] : rB[ty];
      Gr.rR = X == 0 ? rB[ty] : rA[ty];
      for (long e : memg[ty]) { if (inX(X, e)) Gr.US++; if (inX(1 - X, e)) Gr.UR++; }
      const double rmax = max({Gr.rS, Gr.rR, 0.05});
      long l;
      bool fin = true;  // size the group so that its delta = 0 buckets are final (E[hidden] < tau_h)
      if (ty == 0) {
        Gr.gen = sparse_gen++;
        const double cc = P.cs[min<size_t>(Gr.gen, P.cs.size() - 1)];
        l = llround(cc * rmax);
        fin = Gr.gen >= P.gen_final;
      } else {
        l = llround(P.c_dense * rmax);
      }
      l = min<long>(l, max<long>(P.lmin, ty == 0 ? Gr.US + 8 : P.hcap * (Gr.US + 8)));
      if (fin && P.hid_fac > 0) l = max<long>(l, min<long>((long)ceil(P.hid_fac * Gr.rS * Gr.rR / P.tau_h), P.hcap * (Gr.US + 8)));
      Gr.l = max<long>(P.lmin, l);
      Gr.b0 = b0;
      b0 += Gr.l;
      L.grp.push_back(Gr);
    }
    L.l = b0;
    L.bg.assign(L.l, 0);
    for (size_t g = 0; g < L.grp.size(); ++g)
      for (long j = L.grp[g].b0; j < L.grp[g].b0 + L.grp[g].l; ++j) L.bg[j] = (int)g;
    L.cS.assign(L.l, 0); L.cR.assign(L.l, 0);
    L.boff.assign(L.l + 1, 0);
    vector<pair<long, int>> mb;
    for (size_t g = 0; g < L.grp.size(); ++g) {
      const Group &Gr = L.grp[g];
      for (long e : memg[Gr.type]) {
        int j = (int)(Gr.b0 + (long)(((__uint128_t)mix64(id[e] ^ L.seed ^ (0x5151ULL * (g + 1))) * (u64)Gr.l) >> 64));
        mb.push_back({e, j});
        if (inX(X, e)) L.cS[j]++;
        if (inX(1 - X, e)) L.cR[j]++;
        L.boff[j + 1]++;
        loc[e] = L.id; locb[e] = j;
      }
    }
    for (long j = 0; j < L.l; ++j) L.boff[j + 1] += L.boff[j];
    L.bmem.resize(mb.size());
    {
      vector<long> pos(L.boff.begin(), L.boff.end() - 1);
      for (auto &x : mb) L.bmem[pos[x.second]++] = x.first;
    }
    for (auto &Gr : L.grp) { L.US += Gr.US; L.UR += Gr.UR; }
    L.pooled.assign(L.l, 0);
    L.pA.assign(L.l, 0); L.pB.assign(L.l, 0);
    L.pendS.assign(L.l, 0); L.pendR.assign(L.l, 0);
    // coarse code sized from the public model
    double bits = 16 + 32 * (double)L.grp.size() + 32;  // level header (group sizes, |U_S| per group) + hash
    L.P = 0;
    for (int p = 0; p < 3; ++p) {
      double H = 0;
      const double em = first ? 1 + P.est_m : 1.0;  // first level: size for a slightly larger unique mass
      for (auto &Gr : L.grp) H += plane_entropy(em * Gr.rR / Gr.l, em * Gr.rS / Gr.l, p) * Gr.l;
      // plane 2 is skipped only for a single large sparse group with negligible model entropy (it resolves
      // +2/-2 and +1/-3); in dense or small levels the broad priors would otherwise push buckets in loops
      bool dense_any = false;
      for (auto &Gr : L.grp) dense_any |= Gr.type == 1;
      if (p == 2 && H < P.plane_min && !dense_any && L.l >= 1000) break;
      L.Hm.push_back(H);
      L.P = p + 1;
    }
    for (int p = 0; p < L.P; ++p) {
      const double hpb = L.Hm[p] / L.l;
      const bool sp = hpb <= 0.4;  // sparse plane 0 / sparse plane 1 (later levels) have their own sizing
      const double cov = p == 0 ? (sp ? P.cov0s : P.cov0) : (p == 1 ? (sp && hpb < 0.15 ? P.cov1s : P.cov1) : P.cov2);
      const double cad = p == 0 ? P.cadd0 : (p == 1 ? P.cadd1 : P.cadd2);
      const double csq = p == 0 ? (sp ? P.csq0s : P.csq0) : (p == 1 ? (sp && hpb < 0.15 ? P.csq1s : P.csq1) : P.csq2);
      long rows = max<long>(8, (long)ceil(cov * L.Hm[p] + csq * sqrt(L.Hm[p]) + cad));
      if (P.small_floor && p <= 1) {
        // small levels: the estimated unique mass is unreliable, so size for an upper quantile of the number of
        // odd buckets (k_hi = k + 3 sqrt(k) + 3): plane 0 needs ~k_hi log2(e l / k_hi) bits, plane 1 ~k_hi (its
        // bit is ~uniform on odd buckets). Binding only at small levels.
        double k = 0;
        for (auto &Gr : L.grp) k += (first ? 1 + P.est_m : 1.0) * (Gr.rS + Gr.rR);
        const double kh = k + 3 * sqrt(k) + 3;
        const double fl = p == 0 ? P.sf_fac * kh * log2(2.718281828 * L.l / kh) + 20 : kh + 16;
        if (k < 64) rows = max<long>(rows, (long)ceil(fl));
      }
      Plane Gp;
      build_plane(Gp, L.l, rows, hpb > 0.4 ? P.cmix_d : (hpb > 0.15 ? P.cmix_m : P.cmix_s), mix64(L.seed ^ (0xC0A5E0ULL + p)));
      vector<char> x(L.l);
      for (long j = 0; j < L.l; ++j) x[j] = (L.cS[j] >> p) & 1;
      vector<char> s;
      syndrome(Gp, x, s);
      L.G.push_back(std::move(Gp));
      L.syn.push_back(std::move(s));
      L.xb.push_back(vector<char>());
      bits += rows + 16;
    }
    LvStat st;
    st.id = L.id; st.S = X; st.t0 = tt; st.l = L.l; st.ngrp = (int)L.grp.size();
    for (auto &Gr : L.grp) {
      (Gr.type == 0 ? st.ls : st.ld) += Gr.l;
      st.rA += X == 0 ? Gr.rS : Gr.rR;
      st.rB += X == 0 ? Gr.rR : Gr.rS;
    }
    st.UA = X == 0 ? L.US : L.UR; st.UB = X == 0 ? L.UR : L.US;
    for (long e : L.bmem) { if (uniqX(0, e)) st.trueA++; if (uniqX(1, e)) st.trueB++; }
    st.planes = L.P;
    for (int p = 0; p < L.P; ++p) { st.plane_Hm[p] = L.Hm[p]; st.plane_bits[p] = L.G[p].nr + 16; st.coarse_Hmodel += L.Hm[p]; }
    st.coarse_bits = bits;
    {
      double He = 0;
      for (auto &Gr : L.grp) {
        map<int, long> h;
        for (long j = Gr.b0; j < Gr.b0 + Gr.l; ++j) h[L.cR[j] - L.cS[j]]++;
        for (auto &kv : h) He -= kv.second * log2((double)kv.second / Gr.l);
      }
      st.coarse_Hemp = He;
    }
    // R's priors
    L.tab.resize(L.grp.size());
    L.cmaxg.assign(L.grp.size(), 0);
    for (long j = 0; j < L.l; ++j) L.cmaxg[L.bg[j]] = max(L.cmaxg[L.bg[j]], max(L.cR[j], L.cS[j]));
    for (size_t g = 0; g < L.grp.size(); ++g) {
      Group &Gr = L.grp[g];
      Gr.qR = Gr.UR > 0 ? min(1.0, Gr.rR / Gr.UR) : 0;
      Gr.lS = Gr.rS / Gr.l;
      make_tab(L, (int)g);
    }
    L.state = 0;
    L.stat = (int)R.lv.size();
    R.lv.push_back(st);
    lv.push_back(std::move(L));
    Level &LL = lv.back();
    bool ok = coarse_decode(LL, R.lv[LL.stat]);
    if (P.verbose)
      fprintf(stderr, "  t%d level %d S=%c groups=%zu l=%ld (sparse %ld dense %ld) US=%ld UR=%ld rA=%.2f rB=%.2f trueA=%ld trueB=%ld planes=%d bits=%.0f decode=%d\n",
              tt, LL.id, X ? 'B' : 'A', LL.grp.size(), LL.l, R.lv[LL.stat].ls, R.lv[LL.stat].ld, LL.US, LL.UR, R.lv[LL.stat].rA,
              R.lv[LL.stat].rB, R.lv[LL.stat].trueA, R.lv[LL.stat].trueB, LL.P, bits, (int)ok);
    if (ok) { LL.state = 3; LL.tk = tt; }
    else { LL.state = 1; LL.attempts = 1; }
    first = false;
    R.levels++;
    return bits;
  };

  // ---- one fine side; decS: S decodes its sections (delta < 0) from R's sketch. Returns flag bits.
  auto fine_side = [&](Level &L, bool decS, FineOut &FO, double &bits_out, vector<char> &flagged_bucket) -> double {
    const int D = decS ? L.S : 1 - L.S, O = 1 - D;
    vector<long> secb;
    long nimp = 0;  // S sees |delta| > her own count: impossible, the coarse decode was wrong here -> flag
    for (long j = 0; j < L.l; ++j) {
      if (L.X[j]) continue;
      if (decS && L.dh[j] < 0 && -L.dh[j] > L.cS[j]) { flagged_bucket[j] = 1; ++nimp; continue; }
      if (decS ? L.dh[j] < 0 : L.dh[j] > 0) secb.push_back(j);
    }
    vector<long> vars;
    vector<u64> vid;
    vector<int> soff{0}, scnt;
    vector<char> truth, snoise;
    vector<u64> noise;
    double exp_noise = 0, w0n = 0;
    for (long j : secb) {
      int sn = 0;
      for (long q = L.boff[j]; q < L.boff[j + 1]; ++q) {
        long e = L.bmem[q];
        if (inX(D, e)) { vars.push_back(e); vid.push_back(id[e]); truth.push_back(uniqX(D, e)); }
        else if (uniqX(O, e)) { noise.push_back(id[e]); sn = 1; }
      }
      soff.push_back((int)vars.size());
      scnt.push_back(abs(L.dh[j]));
      snoise.push_back((char)sn);
      double eR, eS;
      cond_u2(L, L.bg[j], L.cR[j], L.dh[j], eR, eS);
      exp_noise += (O == L.S) ? eS : eR;
      const Group &Gr = L.grp[L.bg[j]];
      w0n += Gr.lS * (Gr.qR * L.cR[j]);
    }
    const double w0 = secb.empty() ? 0 : w0n / secb.size();
    const bool fp = (int)secb.size() <= P.fp_max;
    const bool lvl0 = L.id == 0;
    const double ovh0 = P.ovh_auto ? ((double)n / (R.ahat + R.bhat) > 200 ? 1.8 : 1.6) : P.ovh;  // public rule from n and the estimates
    const double ovh = (!lvl0 && P.ovh_last > 0) ? P.ovh_last : ovh0;
    vector<char> decided, flag;
    FO = fine_stage(P, vars, vid, soff, scnt, truth, noise, snoise, fp, ovh, L.seed ^ (decS ? 0xA11CEULL : 0xB0BULL), w0, exp_noise,
                    decided, flag);
    bits_out = (double)FO.rows + 16;
    if (P.verbose)
      fprintf(stderr, "    fine L%d dec=%c sections=%zu vars=%zu rows=%ld flagged=%ld bad=%ld wrong_unfl=%ld unsat=%ld fp=%d noise=%zu expnoise=%.2f\n",
              L.id, D ? 'B' : 'A', secb.size(), vars.size(), FO.rows, FO.flagged, FO.flagged_bad, FO.wrong_unflagged, FO.unsat, (int)fp,
              noise.size(), exp_noise);
    long nfl = nimp;
    FO.flagged += nimp;
    map<long, vector<long>> &tent = decS ? L.tS : L.tR;
    for (size_t s = 0; s < secb.size(); ++s) {
      if (flag[s]) {
        flagged_bucket[secb[s]] = 1; ++nfl;
        vector<long> &tv = tent[secb[s]];
        for (int i = soff[s]; i < soff[s + 1]; ++i) if (decided[i]) tv.push_back(vars[i]);
        continue;
      }
      bool any = false;
      for (int i = soff[s]; i < soff[s + 1]; ++i)
        if (decided[i]) { com[D][vars[i]] = 1; any = true; }
      if (any) ver[D]++;
    }
    // count + enumerative index set; for R's flags also |delta| (2 bits each) since S only knows '+'
    return log2((double)secb.size() + 1) + (nfl ? lchoose((double)secb.size(), (double)nfl) : 0) + (decS ? 0 : 2.0 * nfl);
  };
  // ---- verification of a flagged bucket j (decoder D, tentative uniques tv) by the other party O.
  // D sends fp(D's elements minus tv) [fpv_g bits] and a short hash of each element of tv [fpv_t bits].
  // O accepts iff no element of tv is one of O's elements (a common element wrongly taken as unique would
  // show up) and O's elements = (D's believed commons) + a set U of at most two O-elements (found by
  // matching the fingerprint difference). On acceptance D commits tv and O commits U. Returns bits D sends.
  auto verify = [&](Level &L, long j, int D, const vector<long> &tv, bool &ok) -> double {
    const int O = 1 - D;
    double bits = P.fpv_g + P.fpv_t * (double)tv.size();
    ok = true;
    for (long e : tv) if (inX(O, e)) { ok = false; break; }  // wrong decision visible to O (exact)
    vector<long> Uo;
    if (ok) {
      // D's believed commons must all be O's elements; the remainder of O's elements is U
      for (long q = L.boff[j]; q < L.boff[j + 1]; ++q) {
        long e = L.bmem[q];
        bool inD = inX(D, e), inO = inX(O, e);
        bool t = find(tv.begin(), tv.end(), e) != tv.end();
        if (inD && !t && !inO) { ok = false; break; }   // D's "common" element missing at O -> mismatch
        if (inO && !inD) Uo.push_back(e);
      }
      if ((long)Uo.size() > P.fpv_k) ok = false;
    }
    if (ok) {
      for (long e : tv) com[D][e] = 1;
      if (!tv.empty()) ver[D]++;
      for (long e : Uo) com[O][e] = 1;
      if (!Uo.empty()) ver[O]++;
    }
    return bits;
  };

  auto pool_add = [&](Level &L, long j, int ty, double eA, double eB) { L.pooled[j] = (char)ty; L.pA[j] = eA; L.pB[j] = eB; };
  auto pool_count = [&]() {
    long cnt = 0;
    for (auto &L : lv)
      for (long j = 0; j < L.l; ++j) cnt += L.pooled[j] != 0;
    return cnt;
  };
  auto exp_bucket = [&](const Level &L, long j, double &eA, double &eB) {
    double eR, eS;
    cond_u2(L, L.bg[j], L.cR[j], L.dh[j], eR, eS);
    eA = L.S == 0 ? eS : eR;
    eB = L.S == 0 ? eR : eS;
  };

  // ------------------------------------------------------------------ event loop
  int t;
  for (t = 1; t <= P.max_msgs && !finished; ++t) {
    const int X = (t % 2 == 1) ? 0 : 1;
    double mbits = 32;
    int comps = 0;
    for (size_t li = 0; li < lv.size(); ++li) {
      Level &L = lv[li];
      LvStat &st = R.lv[L.stat];
      const int Sx = L.S, Rx = 1 - L.S;
      if (L.state == 1 && X == Rx) {
        mbits += 16 + 3; ++comps; st.nacks++;
        L.state = 2;
      } else if (L.state == 2 && X == Sx) {
        for (int p = 0; p < L.P; ++p) {
          if (!(L.nack_mask >> p & 1)) continue;
          long add = max<long>(8, (long)ceil((L.G[p].nr0 < 400 ? 0.25 : P.ctop) * L.G[p].nr0 * (P.ctop_geo ? (double)(1 << min(L.attempts - 1, 6)) : 1.0)));
          topup_plane(L.G[p], add, mix64(L.seed ^ (0x7095ULL + p * 131 + L.attempts * 7919)));
          vector<char> x(L.l);
          for (long j = 0; j < L.l; ++j) x[j] = (L.cS[j] >> p) & 1;
          syndrome(L.G[p], x, L.syn[p]);
          mbits += add + 16;
          st.coarse_bits += add + 16;
          if (L.planes_done > p) L.planes_done = p;
        }
        ++comps;
        bool ok = coarse_decode(L, st);
        if (ok) { L.state = 3; L.tk = t; }
        else if (++L.attempts > P.ctop_max) { R.coarse_abort = true; finished = true; break; }
        else L.state = 1;
      } else if (L.state == 3 && X == Rx && t > L.tk) {
        // signs (per group adaptive KT code over {0,+,-1,-2,-3,X}) + requested S-fine length + refit (32/group)
        double sb = 16 + 16 + 32.0 * L.grp.size();
        long zeros = 0;
        for (auto &Gr : L.grp) {
          vector<long> cnt(6, 0);
          for (long j = Gr.b0; j < Gr.b0 + Gr.l; ++j) {
            if (L.X[j]) cnt[5]++;
            else if (L.dh[j] == 0) { cnt[0]++; zeros++; }
            else if (L.dh[j] > 0) cnt[1]++;
            else cnt[1 + min(3, -L.dh[j])]++;
          }
          sb += kt_bits(cnt);
        }
        st.sign_bits = sb;
        for (long j = 0; j < L.l; ++j)
          if (!L.X[j] && L.dh[j] != L.cR[j] - L.cS[j]) st.dh_wrong++;
        double fbS = 0;
        vector<char> flS(L.l, 0);
        L.flbS = fine_side(L, true, st.fS, fbS, flS);
        st.fineS_bits = fbS;
        mbits += sb + fbS; comps += 2;
        L.pendS = flS;
        // delta = 0 buckets: expected hidden uniques per group; carry over if >= tau_h. X buckets -> dense pool.
        vector<double> hid(L.grp.size(), 0);
        long hid_true = 0;
        for (long j = 0; j < L.l; ++j) {
          if (L.X[j] || L.dh[j] != 0) continue;
          double eA, eB;
          exp_bucket(L, j, eA, eB);
          hid[L.bg[j]] += eA + eB;
          for (long q = L.boff[j]; q < L.boff[j + 1]; ++q) hid_true += uniqX(0, L.bmem[q]) || uniqX(1, L.bmem[q]);
        }
        st.zeros = zeros;
        for (double h : hid) st.hidden_exp += h;
        st.hidden_true = hid_true;
        // per group: E[hidden] > h_pipe -> carry the delta=0 buckets to the next level now (pipelined);
        // otherwise S verifies them with a 32-bit hash in her next message (tau_h > 0 skips tiny ones unverified)
        L.zh.assign(L.grp.size(), 0);
        L.zfail.assign(L.grp.size(), 0);
        L.zhid = hid;
        vector<char> carry(L.grp.size(), 0);
        for (size_t g = 0; g < L.grp.size(); ++g) {
          if (L.grp[g].type == 0 && hid[g] > P.h_pipe) carry[g] = 1;  // dense groups: always hash-verified
          else if (hid[g] >= P.tau_h) L.zh[g] = 1;
        }
        for (long j = 0; j < L.l; ++j) {
          double eA, eB;
          if (L.X[j]) {
            exp_bucket(L, j, eA, eB);
            pool_add(L, j, 2, eA + P.x_extra, eB + P.x_extra);
            st.pushed++;
          } else if (L.dh[j] == 0 && carry[L.bg[j]]) {
            exp_bucket(L, j, eA, eB);
            pool_add(L, j, L.grp[L.bg[j]].type == 0 ? 1 : 2, eA, eB);
          }
        }
        L.ts = t;
        L.state = 4;
      } else if (L.state == 4 && X == Sx && t > L.ts) {
        // S's flags with verification data; R verifies each flagged bucket on receipt
        double vb = 0;
        long nv = 0;
        for (auto &kv : L.tS) {
          bool ok;
          vb += verify(L, kv.first, Sx, kv.second, ok);
          ++nv;
          if (!ok) { L.failS.push_back(kv.first); st.vfail++; }
        }
        // buckets S found impossible (|delta| > c_S) carry no verification data and always fail
        for (long j = 0; j < L.l; ++j)
          if (L.pendS[j] && !L.tS.count(j)) L.failS.push_back(j);
        st.vbits += vb; st.nver += nv;
        mbits += vb;
        double fbR = 0;
        vector<char> flR(L.l, 0);
        L.flbR = fine_side(L, false, st.fR, fbR, flR);
        st.fineR_bits = fbR;
        mbits += fbR + L.flbS; comps += 2;
        st.flag_bits += L.flbS;
        // zero-bucket hashes: S's elements vs R's elements in the delta=0 buckets of each verified group
        for (size_t g = 0; g < L.grp.size(); ++g) {
          if (!L.zh[g]) continue;
          mbits += 32;
          st.zhash_bits += 32;
          bool same = true;
          for (long j = L.grp[g].b0; j < L.grp[g].b0 + L.grp[g].l && same; ++j) {
            if (L.X[j] || L.dh[j] != 0) continue;
            for (long q = L.boff[j]; q < L.boff[j + 1]; ++q) {
              long e = L.bmem[q];
              if (inX(0, e) != inX(1, e)) { same = false; break; }
            }
          }
          L.zfail[g] = !same;
          st.zfail += !same;
        }
        L.pendR = flR;
        L.pendS.assign(L.l, 0);
        L.tf = t;
        L.state = 5;
      } else if (L.state == 5 && X == Rx && t > L.tf) {
        // R confirms S's flagged buckets (1 bit each); failures go to the pool
        if (!L.tS.empty() || !L.failS.empty()) { mbits += 16 + (double)(L.tS.size() + 1); st.vbits += 16 + (double)(L.tS.size() + 1); }
        for (long j : L.failS) { double eA, eB; exp_bucket(L, j, eA, eB); pool_add(L, j, 2, eA + P.flag_extra, eB + P.flag_extra); }
        // R's flags with verification data; S verifies on receipt
        long nf = 0;
        for (long j = 0; j < L.l; ++j) nf += L.pendR[j];
        if (nf) { mbits += 16 + L.flbR; st.flag_bits += 16 + L.flbR; ++comps; }
        for (auto &kv : L.tR) {
          bool ok;
          double vb = verify(L, kv.first, Rx, kv.second, ok);
          mbits += vb; st.vbits += vb; st.nver++;
          if (!ok) { L.failR.push_back(kv.first); st.vfail++; }
        }
        // failed zero-bucket hashes: R announces them (1 bit per verified group) and the buckets are carried over,
        // with the expected hidden mass raised to at least one pair
        long nz = 0;
        for (size_t g = 0; g < L.grp.size(); ++g) {
          if (!L.zh[g]) continue;
          ++nz;
          if (!L.zfail[g]) continue;
          const double sc = max(1.0, 2.0 / max(1e-9, L.zhid[g]));
          for (long j = L.grp[g].b0; j < L.grp[g].b0 + L.grp[g].l; ++j) {
            if (L.X[j] || L.dh[j] != 0) continue;
            double eA, eB;
            exp_bucket(L, j, eA, eB);
            pool_add(L, j, L.grp[g].type == 0 ? 1 : 2, eA * sc, eB * sc);
          }
        }
        if (nz) { mbits += nz; st.zhash_bits += nz; }
        L.pendR.assign(L.l, 0);
        L.state = L.tR.empty() ? 7 : 6;
      } else if (L.state == 6 && X == Sx) {
        // S confirms R's flagged buckets; failures go to the pool
        mbits += 16 + (double)(L.tR.size() + 1); st.vbits += 16 + (double)(L.tR.size() + 1);
        for (long j : L.failR) { double eA, eB; exp_bucket(L, j, eA, eB); pool_add(L, j, 2, eA + P.flag_extra, eB + P.flag_extra); }
        L.state = 7;
      }
    }
    if (finished) break;
    if (first || pool_count() > 0) {
      mbits += create_level(X, t) + 16;
      ++comps;
      if (P.conly) {  // coarse-only test: first level's coarse code, with its NACK/top-up rounds
        Level &L = lv.back();
        LvStat &st = R.lv[L.stat];
        while (L.state == 1 && L.attempts <= P.ctop_max) {
          for (int p = 0; p < L.P; ++p) {
            if (!(L.nack_mask >> p & 1)) continue;
            long add = max<long>(8, (long)ceil((L.G[p].nr0 < 400 ? 0.25 : P.ctop) * L.G[p].nr0 * (P.ctop_geo ? (double)(1 << min(L.attempts - 1, 6)) : 1.0)));
            topup_plane(L.G[p], add, mix64(L.seed ^ (0x7095ULL + p * 131 + L.attempts * 7919)));
            vector<char> x(L.l);
            for (long j = 0; j < L.l; ++j) x[j] = (L.cS[j] >> p) & 1;
            syndrome(L.G[p], x, L.syn[p]);
            st.coarse_bits += add + 16 + 19;
            if (L.planes_done > p) L.planes_done = p;
          }
          st.nacks++;
          if (coarse_decode(L, st)) L.state = 3; else L.attempts++;
        }
        R.ok = L.state == 3;
        R.bits = st.coarse_bits;
        R.msgs = 1 + 2 * st.nacks;
        R.secs = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
        return R;
      }
    }
    // final hashes: a party sends h(its intersection) once its own result is fixed and it knows of no pending
    // work other than the other party's possible flags; the second hash is sent only after a successful
    // comparison and doubles as the ACK.
    bool can = pool_count() == 0;
    for (auto &L : lv) {
      if (L.state == 7) continue;
      if (L.state == 5 && X == L.S && L.tS.empty() && L.failS.empty()) continue;  // waiting only for R's flags
      can = false;
    }
    if (can && hash_sent_ver[X] != ver[X]) {
      mbits += 64; R.hashes++; R.hash_bits += 64;
      if (hash_recv[X] && hash_recv_ver[X] == ver[1 - X]) {
        bool eq = true;
        for (long e = 0; e < N && eq; ++e) {
          bool ia = inX(0, e) && !com[0][e], ib = inX(1, e) && !com[1][e];
          if (ia != ib) eq = false;
        }
        if (!eq) R.detected = true;
        finished = true;
      }
      hash_sent_ver[X] = ver[X];
      hash_recv[1 - X] = true;
      hash_recv_ver[1 - X] = ver[X];
      ++comps;
    }
    if (P.verbose)
      fprintf(stderr, "t%d %c bits %.0f comps %d can %d hashes %d ver %d/%d fin %d det %d\n", t, X ? 'B' : 'A', mbits, comps, (int)can,
              R.hashes, ver[0], ver[1], (int)finished, (int)R.detected);
    R.bits += mbits;
    R.msgs = t;
  }
  if (!finished) R.timeout = true;
  for (long e = 0; e < N; ++e) {
    if (uniqX(0, e) && !com[0][e]) R.leftA++;
    if (uniqX(1, e) && !com[1][e]) R.leftB++;
    if (!uniqX(0, e) && com[0][e]) R.wrongA++;
    if (!uniqX(1, e) && com[1][e]) R.wrongB++;
  }
  const bool exact = (R.leftA + R.leftB + R.wrongA + R.wrongB == 0);
  bool eq = true;
  for (long e = 0; e < N && eq; ++e) {
    bool ia = inX(0, e) && !com[0][e], ib = inX(1, e) && !com[1][e];
    if (ia != ib) eq = false;
  }
  R.ok = finished && !R.detected && !R.coarse_abort && exact;
  R.silent = finished && !R.detected && !R.coarse_abort && !exact;  // hashes matched but the result is wrong
  (void)eq;
  R.secs = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
  return R;
}

int main(int argc, char **argv) {
  Params P;
  string args;
  for (int i = 1; i < argc; ++i) {
    string s = argv[i];
    args += (i > 1 ? " " : "") + s;
    size_t eq = s.find('=');
    if (eq == string::npos) continue;
    string k = s.substr(0, eq), v = s.substr(eq + 1);
    auto list = [&](vector<double> &out) {
      out.clear();
      size_t p = 0;
      while (p <= v.size()) {
        size_t c = v.find(',', p);
        out.push_back(atof(v.substr(p, c == string::npos ? string::npos : c - p).c_str()));
        if (c == string::npos) break;
        p = c + 1;
      }
    };
    if (k == "n") P.n = atol(v.c_str());
    else if (k == "a") P.a = atol(v.c_str());
    else if (k == "b") P.b = atol(v.c_str());
    else if (k == "c") list(P.cs);
    else if (k == "cov0") P.cov0 = atof(v.c_str());
    else if (k == "cov1") P.cov1 = atof(v.c_str());
    else if (k == "cov2") P.cov2 = atof(v.c_str());
    else if (k == "cadd0") P.cadd0 = atof(v.c_str());
    else if (k == "cadd1") P.cadd1 = atof(v.c_str());
    else if (k == "cadd2") P.cadd2 = atof(v.c_str());
    else if (k == "cmix_d") P.cmix_d = parse_kd(v);
    else if (k == "cmix_s") P.cmix_s = parse_kd(v);
    else if (k == "cmix_m") P.cmix_m = parse_kd(v);
    else if (k == "plane_min") P.plane_min = atof(v.c_str());
    else if (k == "amb_thr") P.amb_thr = atof(v.c_str());
    else if (k == "ctop") P.ctop = atof(v.c_str());
    else if (k == "ctop_max") P.ctop_max = atoi(v.c_str());
    else if (k == "citers") P.citers = atoi(v.c_str());
    else if (k == "cgiveup") P.cgiveup = atoi(v.c_str());
    else if (k == "osd_cap") P.osd_cap = atoi(v.c_str());
    else if (k == "osd_margin") P.osd_margin = atoi(v.c_str());
    else if (k == "refit") P.refit = atoi(v.c_str());
    else if (k == "ovh") P.ovh = atof(v.c_str());
    else if (k == "ovh_last") P.ovh_last = atof(v.c_str());
    else if (k == "kdist") P.kdist = parse_kd(v);
    else if (k == "iters") P.iters = atoi(v.c_str());
    else if (k == "dmax") P.dmax = min(3, atoi(v.c_str()));
    else if (k == "soft") P.soft = atoi(v.c_str());
    else if (k == "margin") P.margin = atof(v.c_str());
    else if (k == "eps_min") P.eps_min = atof(v.c_str());
    else if (k == "fp_max") P.fp_max = atoi(v.c_str());
    else if (k == "fp_extra") P.fp_extra = atoi(v.c_str());
    else if (k == "est_sd") P.est_sd = atof(v.c_str());
    else if (k == "est_bias") P.est_bias = atof(v.c_str());
    else if (k == "tau_h") P.tau_h = atof(v.c_str());
    else if (k == "flag_extra") P.flag_extra = atof(v.c_str());
    else if (k == "fpv_g") P.fpv_g = atof(v.c_str());
    else if (k == "fpv_t") P.fpv_t = atof(v.c_str());
    else if (k == "fpv_k") P.fpv_k = atol(v.c_str());
    else if (k == "x_extra") P.x_extra = atof(v.c_str());
    else if (k == "c_dense") P.c_dense = atof(v.c_str());
    else if (k == "hid_fac") P.hid_fac = atof(v.c_str());
    else if (k == "hcap") P.hcap = atol(v.c_str());
    else if (k == "csq0") P.csq0 = atof(v.c_str());
    else if (k == "cov0s") P.cov0s = atof(v.c_str());
    else if (k == "small_floor") P.small_floor = atoi(v.c_str());
    else if (k == "ctop_geo") P.ctop_geo = atoi(v.c_str());
    else if (k == "ovh_auto") P.ovh_auto = atoi(v.c_str());
    else if (k == "sf_fac") P.sf_fac = atof(v.c_str());
    else if (k == "csq0s") P.csq0s = atof(v.c_str());
    else if (k == "cov1s") P.cov1s = atof(v.c_str());
    else if (k == "csq1s") P.csq1s = atof(v.c_str());
    else if (k == "est_m") P.est_m = atof(v.c_str());
    else if (k == "csq1") P.csq1 = atof(v.c_str());
    else if (k == "csq2") P.csq2 = atof(v.c_str());
    else if (k == "h_pipe") P.h_pipe = atof(v.c_str());
    else if (k == "gen_final") P.gen_final = atoi(v.c_str());
    else if (k == "lmin") P.lmin = atol(v.c_str());
    else if (k == "max_msgs") P.max_msgs = atoi(v.c_str());
    else if (k == "conly") P.conly = atoi(v.c_str());
    else if (k == "skip") P.skip = atoi(v.c_str());
    else if (k == "trials") P.trials = atoi(v.c_str());
    else if (k == "threads") P.threads = atoi(v.c_str());
    else if (k == "verbose") P.verbose = atoi(v.c_str());
    else if (k == "dump") P.dump = atoi(v.c_str());
    else if (k == "seed") P.seed = strtoull(v.c_str(), 0, 10);
  }
  vector<Result> res(P.trials);
  atomic<int> next{0};
  vector<thread> th;
  for (int t = 0; t < P.threads; ++t)
    th.emplace_back([&]() {
      for (;;) {
        int i = next++;
        if (i >= P.trials) break;
        res[i] = run_trial(P, P.seed * 1000003ULL + (u64)(i + P.skip) * 7919ULL + 4242);
      }
    });
  for (auto &t : th) t.join();
  const double lb = lchoose(P.n + P.a, P.a) + lchoose(P.n + P.b, P.b);
  int ok = 0, det = 0, sil = 0, tmo = 0, cab = 0;
  double bits = 0, secs = 0, msgs = 0, levels = 0, hashes = 0;
  map<int, int> mh;
  // per level index aggregates
  const int LV = 12;
  vector<double> A(LV * 48, 0);
  auto acc = [&](int i, int f, double v) { if (i < LV) A[i * 48 + f] += v; };
  for (auto &r : res) {
    ok += r.ok; det += r.detected; sil += r.silent; tmo += r.timeout; cab += r.coarse_abort;
    bits += r.bits; secs += r.secs; msgs += r.msgs; levels += r.levels; hashes += r.hashes;
    mh[r.msgs]++;
    for (auto &L : r.lv) {
      int i = L.id;
      acc(i, 0, 1); acc(i, 1, L.l); acc(i, 2, L.trueA); acc(i, 3, L.trueB); acc(i, 4, L.rA); acc(i, 5, L.rB);
      acc(i, 6, L.coarse_bits); acc(i, 7, L.coarse_Hemp); acc(i, 8, L.coarse_Hmodel); acc(i, 9, L.sign_bits);
      acc(i, 10, L.fineS_bits); acc(i, 11, L.fineR_bits); acc(i, 12, L.flag_bits);
      acc(i, 13, L.fS.flagged + L.fR.flagged); acc(i, 14, L.fS.flagged_bad + L.fR.flagged_bad);
      acc(i, 15, L.fS.wrong_unflagged + L.fR.wrong_unflagged); acc(i, 16, L.pushed); acc(i, 17, L.nacks); acc(i, 36, L.ls); acc(i, 37, L.ld); acc(i, 38, L.zfail); acc(i, 39, L.zhash_bits); acc(i, 40, L.nver); acc(i, 41, L.vfail); acc(i, 42, L.vbits);
      acc(i, 18, L.fS.info_bits + L.fR.info_bits); acc(i, 19, L.hidden_exp); acc(i, 20, L.hidden_true);
      acc(i, 21, L.plane_fail_bp[0]); acc(i, 22, L.plane_fail_bp[1]); acc(i, 23, L.plane_fail_bp[2]);
      acc(i, 24, L.plane_osd[0] + L.plane_osd[1] + L.plane_osd[2]); acc(i, 25, L.zeros);
      acc(i, 26, L.plane_bits[0]); acc(i, 27, L.plane_bits[1]); acc(i, 28, L.plane_bits[2]);
      acc(i, 29, L.plane_Hm[0]); acc(i, 30, L.plane_Hm[1]); acc(i, 31, L.plane_Hm[2]); acc(i, 32, L.t0);
      acc(i, 33, L.fS.unsat + L.fR.unsat); acc(i, 34, L.planes); acc(i, 35, L.dh_wrong);
    }
  }
  const int T = P.trials;
  printf("{\"args\":\"%s\",\"n\":%ld,\"a\":%ld,\"b\":%ld,\"trials\":%d,\"seed\":%llu,\"ok\":%d,\"detected\":%d,\"silent\":%d,\"timeout\":%d,"
         "\"coarse_abort\":%d,\"avg_KB\":%.4f,\"lb_KB\":%.4f,\"over_lb\":%.4f,\"avg_msgs\":%.3f,\"avg_levels\":%.2f,\"avg_hashes\":%.2f,"
         "\"avg_secs\":%.2f,\"msg_hist\":{",
         args.c_str(), P.n, P.a, P.b, T, (unsigned long long)P.seed, ok, det, sil, tmo, cab, bits / T / 8000.0, lb / 8000.0, bits / T / lb,
         msgs / T, levels / T, hashes / T, secs / T);
  bool fz = true;
  for (auto &kv : mh) { printf("%s\"%d\":%d", fz ? "" : ",", kv.first, kv.second); fz = false; }
  printf("},\"levels\":[");
  for (int i = 0; i < LV; ++i) {
    double c = A[i * 48];
    if (c == 0) break;
    auto g = [&](int f) { return A[i * 48 + f] / c; };
    auto kb = [&](int f) { return A[i * 48 + f] / T / 8000.0; };
    printf("%s{\"id\":%d,\"runs\":%.0f,\"t0\":%.2f,\"l\":%.0f,\"l_sparse\":%.0f,\"l_dense\":%.0f,\"trueA\":%.1f,\"trueB\":%.1f,\"rA\":%.1f,\"rB\":%.1f,\"planes\":%.2f,"
           "\"coarse_KB\":%.4f,\"coarse_over_Hemp\":%.4f,\"coarse_over_Hmodel\":%.4f,\"p0_bits\":%.1f,\"p1_bits\":%.1f,\"p2_bits\":%.1f,"
           "\"p0_Hm\":%.1f,\"p1_Hm\":%.1f,\"p2_Hm\":%.1f,\"bpfail\":[%.3f,%.3f,%.3f],\"osd\":%.3f,\"nacks\":%.3f,"
           "\"sign_KB\":%.4f,\"fineS_KB\":%.4f,\"fineR_KB\":%.4f,\"flag_KB\":%.4f,\"fine_info_KB\":%.4f,\"flagged\":%.2f,\"flagged_bad\":%.2f,"
           "\"wrong_unflagged\":%.3f,\"unsat\":%.1f,\"pushed\":%.2f,\"zeros\":%.1f,\"hidden_exp\":%.3f,\"hidden_true\":%.3f,\"dh_wrong\":%.3f,\"zfail\":%.3f,\"nver\":%.2f,\"vfail\":%.2f,\"ver_KB\":%.4f}",
           i ? "," : "", i, c, g(32), g(1), g(36), g(37), g(2), g(3), g(4), g(5), g(34), kb(6), A[i * 48 + 6] / max(1.0, A[i * 48 + 7]),
           A[i * 48 + 6] / max(1.0, A[i * 48 + 8]), g(26), g(27), g(28), g(29), g(30), g(31), g(21), g(22), g(23), g(24), g(17), kb(9),
           kb(10), kb(11), kb(12), kb(18), g(13), g(14), g(15), g(33), g(16), g(25), g(19), g(20), g(35), g(38), g(40), g(41), kb(42));
  }
  printf("]}\n");
  if (P.dump) {
    for (int i = 0; i < T; ++i) {
      auto &r = res[i];
      fprintf(stderr, "trial %d ok %d det %d sil %d tmo %d cab %d msgs %d levels %d KB %.3f left %ld/%ld wrong %ld/%ld\n", i, r.ok, r.detected,
              r.silent, r.timeout, r.coarse_abort, r.msgs, r.levels, r.bits / 8000, r.leftA, r.leftB, r.wrongA, r.wrongB);
    }
  }
  return 0;
}
