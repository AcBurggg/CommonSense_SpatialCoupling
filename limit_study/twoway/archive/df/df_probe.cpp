// df_probe.cpp -- probe for a "decode-then-forward" two-way protocol, leg 1 only.
// Alice sends a low-density counter sketch of A (assumed delivered to Bob through an ideal
// Slepian-Wolf code, so Bob knows y = M1_B - M1_A = M 1_{B\A} - M 1_{A\B} exactly).
// Question: how many rows l does Bob need to decode ALL of B\A in one shot, against the
// noise of A\B, and what would the message cost (l * empirical entropy of y)?
//
// Build: g++ -O3 -march=native -std=c++17 -o df_probe df_probe.cpp -lpthread
// Usage: ./df_probe n=100000 dA=1000 dB=1000 k=3 ratio=17 trials=8 threads=8
//   ratio = l / dB.   kdist=2:0.5,3:0.5 for irregular column weights.
//   iters=200 damp=0.3 seed=1 clean=1 (greedy clean-up after BP)
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <thread>
#include <vector>
using namespace std;
typedef uint64_t u64;
static inline u64 sm64(u64 &x) {
  u64 z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}
struct Rng {
  u64 s;
  u64 next() { return sm64(s); }
  u64 below(u64 n) { return (u64)(((__uint128_t)next() * n) >> 64); }
  double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};
struct Params {
  long n = 100000, dA = 1000, dB = 1000;
  int k = 3;
  double ratio = 17, damp = 0.3;
  int iters = 200, trials = 8, threads = 8, verbose = 0, clean = 1;
  u64 seed = 1;
  vector<pair<int, double>> kdist;
};
struct Result {
  long missed = 0, fp = 0, missed_bp = 0, fp_bp = 0;
  int iters = 0;
  double ent_bits = 0, pos_rows = 0;
};
static double lchoose(double n, double k) { return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1); }
static const int SM = 10;   // truncation of the Poisson-binomial sums
static const int TN = 40;   // noise pmf table

static int draw_k(const Params &P, Rng &rng) {
  if (P.kdist.empty()) return P.k;
  double u = rng.uni(), acc = 0;
  for (auto &kd : P.kdist) { acc += kd.second; if (u < acc) return kd.first; }
  return P.kdist.back().first;
}
static void draw_rows(Rng &rng, long l, int k, int *out) {
  for (int t = 0; t < k; ++t) {
    int r; bool dup;
    do { r = (int)rng.below(l); dup = false; for (int u = 0; u < t; ++u) if (out[u] == r) dup = true; } while (dup);
    out[t] = r;
  }
}

static Result run_trial(const Params &P, u64 seed) {
  Rng rng{seed};
  const long nB = P.n + P.dB;          // Bob's candidates: first dB are B\A (true), rest are A∩B
  const long l = llround(P.ratio * P.dB);
  int kmax = P.k; double kavg = P.k;
  if (!P.kdist.empty()) { kavg = 0; for (auto &kd : P.kdist) { kmax = max(kmax, kd.first); kavg += kd.first * kd.second; } }
  vector<long> voff(nB + 1, 0);
  vector<int> vrow; vrow.reserve((size_t)nB * kmax);
  vector<int> tmp(kmax);
  vector<int> y(l, 0);
  for (long j = 0; j < nB; ++j) {
    int k = draw_k(P, rng);
    draw_rows(rng, l, k, tmp.data());
    for (int t = 0; t < k; ++t) { vrow.push_back(tmp[t]); if (j < P.dB) y[tmp[t]]++; }
    voff[j + 1] = (long)vrow.size();
  }
  for (long j = 0; j < P.dA; ++j) {     // Alice-only elements: pure noise for Bob
    int k = draw_k(P, rng);
    draw_rows(rng, l, k, tmp.data());
    for (int t = 0; t < k; ++t) y[tmp[t]]--;
  }
  const long E = (long)vrow.size();
  vector<long> coff(l + 1, 0);
  for (long e = 0; e < E; ++e) coff[vrow[e] + 1]++;
  for (long i = 0; i < l; ++i) coff[i + 1] += coff[i];
  vector<int> cedge(E);
  { vector<long> pos(coff.begin(), coff.end() - 1); for (long e = 0; e < E; ++e) cedge[pos[vrow[e]]++] = (int)e; }
  Result R;
  { // empirical entropy of y (what an ideal Slepian-Wolf code would need per counter)
    map<int, long> h; for (long i = 0; i < l; ++i) h[y[i]]++;
    double H = 0; for (auto &kv : h) { double p = (double)kv.second / l; H -= p * log2(p); }
    R.ent_bits = H * l;
    long pr = 0; for (long i = 0; i < l; ++i) pr += (y[i] > 0); R.pos_rows = pr;
  }
  const double lamA = kavg * P.dA / (double)l;
  double Pn[TN]; { double v = exp(-lamA); for (int t = 0; t < TN; ++t) { Pn[t] = v; v *= lamA / (t + 1); } }
  auto pn = [&](int t) -> double { return (t < 0 || t >= TN) ? 0.0 : Pn[t]; };
  const float L0 = (float)log((double)P.n / P.dB);
  vector<float> v2c(E, L0), c2v(E, 0.f);
  vector<char> hard(nB, 0);
  vector<double> fw, bw, pp;
  const float damp = (float)P.damp;
  long prev_ones = -1; int stable = 0;
  for (int it = 1; it <= P.iters; ++it) {
    for (long i = 0; i < l; ++i) {
      const int D = (int)(coff[i + 1] - coff[i]);
      if (D == 0) continue;
      fw.assign((size_t)(D + 1) * (SM + 1), 0.0);
      bw.assign((size_t)(D + 1) * (SM + 1), 0.0);
      pp.resize(D);
      for (int t = 0; t < D; ++t) pp[t] = 1.0 / (1.0 + exp((double)v2c[cedge[coff[i] + t]]));
      fw[0] = 1.0;
      for (int t = 0; t < D; ++t) {
        const double p = pp[t]; double *a = &fw[(size_t)t * (SM + 1)], *b = &fw[(size_t)(t + 1) * (SM + 1)];
        b[0] = a[0] * (1 - p);
        for (int s = 1; s <= SM; ++s) b[s] = a[s] * (1 - p) + a[s - 1] * p;
      }
      bw[(size_t)D * (SM + 1)] = 1.0;
      for (int t = D - 1; t >= 0; --t) {
        const double p = pp[t]; double *a = &bw[(size_t)(t + 1) * (SM + 1)], *b = &bw[(size_t)t * (SM + 1)];
        b[0] = a[0] * (1 - p);
        for (int s = 1; s <= SM; ++s) b[s] = a[s] * (1 - p) + a[s - 1] * p;
      }
      const int yi = y[i];
      for (int t = 0; t < D; ++t) {
        const double *a = &fw[(size_t)t * (SM + 1)], *b = &bw[(size_t)(t + 1) * (SM + 1)];
        double P0 = 0, P1 = 0;   // likelihood of y given x_e = 0 / 1
        for (int s = 0; s <= SM; ++s) {
          double po = 0; for (int u = 0; u <= s; ++u) po += a[u] * b[s - u];
          P0 += po * pn(s - yi);        // noise count = S - y
          P1 += po * pn(s + 1 - yi);
        }
        if (P0 < 1e-300) P0 = 1e-300;
        if (P1 < 1e-300) P1 = 1e-300;
        float c = (float)log(P0 / P1);
        if (c > 30) c = 30; if (c < -30) c = -30;
        int e = cedge[coff[i] + t];
        c2v[e] = (1 - damp) * c + damp * c2v[e];
      }
    }
    long ones = 0;
    for (long j = 0; j < nB; ++j) {
      float tot = L0;
      for (long e = voff[j]; e < voff[j + 1]; ++e) tot += c2v[e];
      for (long e = voff[j]; e < voff[j + 1]; ++e) { float v = tot - c2v[e]; if (v > 30) v = 30; if (v < -30) v = -30; v2c[e] = v; }
      hard[j] = tot < 0; ones += hard[j];
    }
    R.iters = it;
    if (ones == prev_ones) { if (++stable >= 8) break; } else stable = 0;
    prev_ones = ones;
  }
  for (long j = 0; j < nB; ++j) { if (j < P.dB && !hard[j]) R.missed_bp++; if (j >= P.dB && hard[j]) R.fp_bp++; }
  if (P.clean) {
    // greedy clean-up on the residual r = y - M x: under the noise model every residual row
    // must be <= 0 (noise only). Flip the single element that most improves the Poisson
    // log-likelihood of the residual, until no flip helps.
    vector<int> r(y);
    for (long j = 0; j < nB; ++j) if (hard[j]) for (long e = voff[j]; e < voff[j + 1]; ++e) r[vrow[e]]--;
    auto ll = [&](int res) -> double { int t = -res; return (t < 0) ? -60.0 * (-t) - 5 : log(max(pn(t), 1e-300)); };
    const double prior = log((double)P.n / P.dB);
    bool changed = true; int rounds = 0;
    while (changed && rounds++ < 50) {
      changed = false;
      for (long j = 0; j < nB; ++j) {
        double g = 0;
        if (!hard[j]) { for (long e = voff[j]; e < voff[j + 1]; ++e) { int rr = r[vrow[e]]; g += ll(rr - 1) - ll(rr); } g -= prior; }
        else { for (long e = voff[j]; e < voff[j + 1]; ++e) { int rr = r[vrow[e]]; g += ll(rr + 1) - ll(rr); } g += prior; }
        if (g > 1e-9) {
          int dlt = hard[j] ? +1 : -1;
          for (long e = voff[j]; e < voff[j + 1]; ++e) r[vrow[e]] += dlt;
          hard[j] = !hard[j]; changed = true;
        }
      }
    }
  }
  for (long j = 0; j < nB; ++j) { if (j < P.dB && !hard[j]) R.missed++; if (j >= P.dB && hard[j]) R.fp++; }
  return R;
}

int main(int argc, char **argv) {
  Params P;
  for (int i = 1; i < argc; ++i) {
    string a = argv[i]; size_t eq = a.find('='); if (eq == string::npos) continue;
    string k = a.substr(0, eq), v = a.substr(eq + 1);
    if (k == "n") P.n = atol(v.c_str());
    else if (k == "dA") P.dA = atol(v.c_str());
    else if (k == "dB") P.dB = atol(v.c_str());
    else if (k == "k") P.k = atoi(v.c_str());
    else if (k == "ratio") P.ratio = atof(v.c_str());
    else if (k == "damp") P.damp = atof(v.c_str());
    else if (k == "iters") P.iters = atoi(v.c_str());
    else if (k == "trials") P.trials = atoi(v.c_str());
    else if (k == "threads") P.threads = atoi(v.c_str());
    else if (k == "verbose") P.verbose = atoi(v.c_str());
    else if (k == "clean") P.clean = atoi(v.c_str());
    else if (k == "seed") P.seed = strtoull(v.c_str(), 0, 10);
    else if (k == "kdist") {
      size_t p = 0;
      while (p < v.size()) {
        size_t c = v.find(',', p);
        string item = v.substr(p, c == string::npos ? string::npos : c - p);
        size_t col = item.find(':');
        P.kdist.push_back({atoi(item.substr(0, col).c_str()), atof(item.substr(col + 1).c_str())});
        if (c == string::npos) break;
        p = c + 1;
      }
    }
  }
  vector<Result> res(P.trials);
  atomic<int> next{0};
  vector<thread> th;
  for (int t = 0; t < P.threads; ++t)
    th.emplace_back([&]() { for (;;) { int i = next++; if (i >= P.trials) break; res[i] = run_trial(P, P.seed * 1000003ULL + i * 7919ULL + 99); } });
  for (auto &t : th) t.join();
  int full = 0; double miss = 0, fp = 0, mbp = 0, fbp = 0, ent = 0, its = 0;
  for (auto &r : res) { full += (r.missed == 0 && r.fp == 0); miss += r.missed; fp += r.fp; mbp += r.missed_bp; fbp += r.fp_bp; ent += r.ent_bits; its += r.iters; }
  const int T = P.trials;
  double kavg = P.k; if (!P.kdist.empty()) { kavg = 0; for (auto &kd : P.kdist) kavg += kd.first * kd.second; }
  double lbB = lchoose(P.n + P.dB, P.dB) / log(2.0), lbA = lchoose(P.n + P.dA, P.dA) / log(2.0);
  printf("{\"n\":%ld,\"dA\":%ld,\"dB\":%ld,\"kavg\":%.3f,\"ratio\":%.3f,\"l\":%ld,\"trials\":%d,\"full\":%d,"
         "\"missed\":%.2f,\"fp\":%.2f,\"missed_bp\":%.2f,\"fp_bp\":%.2f,\"avg_iters\":%.1f,"
         "\"leg1_entropy_KB\":%.4f,\"lbB_KB\":%.4f,\"lbA_KB\":%.4f,\"leg1_over_lbB\":%.4f,"
         "\"df_ideal_total_over_lb\":%.4f}\n",
         P.n, P.dA, P.dB, kavg, P.ratio, llround(P.ratio * P.dB), T, full, miss / T, fp / T, mbp / T, fbp / T, its / T,
         ent / T / 8192, lbB / 8192, lbA / 8192, ent / T / lbB, (ent / T + lbA) / (lbA + lbB));
  return 0;
}
