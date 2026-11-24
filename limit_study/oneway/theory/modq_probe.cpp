// modq_probe.cpp -- probe: one-way SetX where Alice sends every counter of M*1_A modulo q,
// raw (log2 q bits per counter, no entropy coder, no BCH patch), and Bob runs a modulo-aware
// sum-product BP on  y = (M 1_B - M 1_A) mod q = M x mod q,  x = 1_{B\A} in {0,1}^n, d-sparse.
// q = 2 is binary LDPC syndrome decoding of a Bernoulli(d/n) source.
//
// Build: g++ -O3 -march=native -std=c++17 -o modq_probe modq_probe.cpp -lpthread
// Usage: ./modq_probe n=101000 d=1000 q=2 k=4 ratio=10 matrix=uniform trials=8 threads=8
//   kdist=3:0.6,8:0.4   irregular column weights (overrides k)
//   matrix=sc wfrac=0.05  spatial coupling (position s in [0,l-W], rows in [s,s+W))
//   iters=300 damp=0.0 seed=1 dscale=1.0 (prior uses d*dscale)
// Output: one JSON line. cost_bits = l*log2(q) + hash_bits(64).
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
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
  long n = 101000, d = 1000;
  int q = 2, k = 4;
  double ratio = 10, wfrac = 0.05, damp = 0, dscale = 1.0;
  string matrix = "uniform";
  int iters = 300, trials = 8, threads = 8, verbose = 0;
  u64 seed = 1;
  vector<pair<int, double>> kdist;
};
struct Result {
  bool ok = false, silent = false;
  int iters = 0;
  long unsat = 0, wrong = 0;
  // ranking diagnostic for a Gaussian-elimination (ordered-statistics) finish: number of true
  // elements NOT among the c*l most-likely-one candidates, best over iterations
  long out50 = 1 << 30, out90 = 1 << 30, out90e = 1 << 30, out90_final = 0;
  int best_it = 0;
};
static double lchoose(double n, double k) { return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1); }

static Result run_trial(const Params &P, u64 seed) {
  Rng rng{seed};
  const long n = P.n, d = P.d;
  const long l = llround(P.ratio * d);
  const int q = P.q;
  int kmax = P.k;
  for (auto &kd : P.kdist) kmax = max(kmax, kd.first);
  long W = max<long>(kmax, llround(P.wfrac * l));
  if (W > l) W = l;
  const bool sc = (P.matrix == "sc");
  vector<long> voff(n + 1, 0);
  vector<int> vrow;
  vrow.reserve((size_t)n * kmax);
  vector<int> tmp(kmax);
  for (long j = 0; j < n; ++j) {
    int k = P.k;
    if (!P.kdist.empty()) {
      double u = rng.uni(), acc = 0;
      k = P.kdist.back().first;
      for (auto &kd : P.kdist) {
        acc += kd.second;
        if (u < acc) { k = kd.first; break; }
      }
    }
    long base = 0, span = l;
    if (sc) { base = (long)rng.below(l - W + 1); span = W; }
    for (int t = 0; t < k; ++t) {
      int r;
      bool dup;
      do {
        r = (int)(base + (long)rng.below(span));
        dup = false;
        for (int u = 0; u < t; ++u) if (tmp[u] == r) dup = true;
      } while (dup);
      tmp[t] = r;
      vrow.push_back(r);
    }
    voff[j + 1] = (long)vrow.size();
  }
  const long E = (long)vrow.size();
  vector<int> syn(l, 0);
  for (long j = 0; j < d; ++j)
    for (long e = voff[j]; e < voff[j + 1]; ++e) syn[vrow[e]] = (syn[vrow[e]] + 1) % q;
  // check adjacency
  vector<long> coff(l + 1, 0);
  for (long e = 0; e < E; ++e) coff[vrow[e] + 1]++;
  for (long i = 0; i < l; ++i) coff[i + 1] += coff[i];
  vector<int> cedge(E);
  {
    vector<long> pos(coff.begin(), coff.end() - 1);
    for (long e = 0; e < E; ++e) cedge[pos[vrow[e]]++] = (int)e;
  }
  const double dp = d * P.dscale;
  const float L0 = (float)log((n - dp) / dp);
  vector<float> v2c(E, L0), c2v(E, 0.f);
  vector<char> hard(n, 0);
  vector<int> hs(l);
  vector<float> totv(n, L0), ema(n, L0), scratch(n);
  auto outside = [&](const vector<float> &vals, double c) -> long {
    long K = (long)floor(c * l);
    if (K >= n) return 0;
    std::copy(vals.begin(), vals.end(), scratch.begin());
    std::nth_element(scratch.begin(), scratch.begin() + K, scratch.end());
    const float tau = scratch[K];
    long cnt = 0;
    for (long j = 0; j < d; ++j) cnt += (vals[j] > tau);
    return cnt;
  };
  const int T = q / 2;  // nontrivial frequencies t = 1..T (conjugates implied)
  vector<double> cs(q), sn(q);
  for (int t = 0; t < q; ++t) { cs[t] = cos(2 * M_PI * t / q); sn[t] = sin(2 * M_PI * t / q); }
  vector<float> lm, ph;
  vector<double> tv;
  if (q == 2) tv.resize(E);
  else { lm.resize((size_t)E * T); ph.resize((size_t)E * T); }
  Result R;
  const float damp = (float)P.damp;
  for (int it = 1; it <= P.iters; ++it) {
    // ---- check pass
    if (q == 2) {
      for (long i = 0; i < l; ++i) {
        double prod = 1.0;
        for (long a = coff[i]; a < coff[i + 1]; ++a) {
          int e = cedge[a];
          double t = tanh(0.5 * (double)v2c[e]);
          if (fabs(t) < 1e-12) t = (t < 0 ? -1e-12 : 1e-12);
          tv[e] = t;
          prod *= t;
        }
        const double sg = syn[i] ? -1.0 : 1.0;
        for (long a = coff[i]; a < coff[i + 1]; ++a) {
          int e = cedge[a];
          double x = sg * prod / tv[e];
          if (x > 0.999999999999) x = 0.999999999999;
          if (x < -0.999999999999) x = -0.999999999999;
          float c = (float)(log1p(x) - log1p(-x));
          c2v[e] = damp > 0 ? (1 - damp) * c + damp * c2v[e] : c;
        }
      }
    } else {
      double LM[32], PH[32];
      for (long i = 0; i < l; ++i) {
        for (int t = 0; t < T; ++t) LM[t] = PH[t] = 0;
        for (long a = coff[i]; a < coff[i + 1]; ++a) {
          int e = cedge[a];
          double p = 1.0 / (1.0 + exp((double)v2c[e]));
          for (int t = 1; t <= T; ++t) {
            double re = 1 - p + p * cs[t], im = p * sn[t];
            double mag = sqrt(re * re + im * im);
            if (mag < 1e-30) mag = 1e-30;
            float a1 = (float)log(mag), a2 = (float)atan2(im, re);
            lm[(size_t)e * T + t - 1] = a1;
            ph[(size_t)e * T + t - 1] = a2;
            LM[t - 1] += a1;
            PH[t - 1] += a2;
          }
        }
        const int s = syn[i], s1 = (syn[i] + q - 1) % q;
        for (long a = coff[i]; a < coff[i + 1]; ++a) {
          int e = cedge[a];
          double Ps = 1.0, Ps1 = 1.0;
          for (int t = 1; t <= T; ++t) {
            double mag = exp(LM[t - 1] - lm[(size_t)e * T + t - 1]);
            double phs = PH[t - 1] - ph[(size_t)e * T + t - 1];
            double w = (2 * t == q) ? 1.0 : 2.0;
            // Re(E_t * omega^{-t r}) = mag*cos(phs - 2 pi t r / q)
            Ps += w * mag * cos(phs - 2 * M_PI * t * s / q);
            Ps1 += w * mag * cos(phs - 2 * M_PI * t * s1 / q);
          }
          if (Ps < 1e-30) Ps = 1e-30;
          if (Ps1 < 1e-30) Ps1 = 1e-30;
          float c = (float)log(Ps / Ps1);
          if (c > 40) c = 40;
          if (c < -40) c = -40;
          c2v[e] = damp > 0 ? (1 - damp) * c + damp * c2v[e] : c;
        }
      }
    }
    // ---- variable pass
    std::fill(hs.begin(), hs.end(), 0);
    for (long j = 0; j < n; ++j) {
      float tot = L0;
      for (long e = voff[j]; e < voff[j + 1]; ++e) tot += c2v[e];
      for (long e = voff[j]; e < voff[j + 1]; ++e) {
        float v = tot - c2v[e];
        if (v > 35) v = 35;
        if (v < -35) v = -35;
        v2c[e] = v;
      }
      hard[j] = tot < 0;
      totv[j] = tot;
      ema[j] = 0.7f * ema[j] + 0.3f * tot;
      if (hard[j])
        for (long e = voff[j]; e < voff[j + 1]; ++e) {
          int r = vrow[e];
          hs[r] = hs[r] + 1 == q ? 0 : hs[r] + 1;
        }
    }
    long unsat = 0;
    for (long i = 0; i < l; ++i) unsat += (hs[i] != syn[i]);
    R.iters = it;
    R.unsat = unsat;
    if (it % 5 == 0 || unsat == 0) {
      long o50 = outside(totv, 0.5), o90 = outside(totv, 0.9), o90e = outside(ema, 0.9);
      if (o90 < R.out90) { R.out90 = o90; R.best_it = it; }
      R.out50 = min(R.out50, o50);
      R.out90e = min(R.out90e, o90e);
      R.out90_final = o90;
    }
    if (P.verbose >= 2 && (it % 10 == 0 || unsat == 0)) {
      long wrong = 0;
      for (long j = 0; j < n; ++j) wrong += (hard[j] != (j < d));
      fprintf(stderr, "it %d unsat %ld wrong %ld\n", it, unsat, wrong);
    }
    if (unsat == 0) break;
  }
  long wrong = 0;
  for (long j = 0; j < n; ++j) wrong += (hard[j] != (j < d));
  R.wrong = wrong;
  R.ok = (R.unsat == 0 && wrong == 0);
  R.silent = (R.unsat == 0 && wrong != 0);
  return R;
}

int main(int argc, char **argv) {
  Params P;
  for (int i = 1; i < argc; ++i) {
    string a = argv[i];
    size_t eq = a.find('=');
    if (eq == string::npos) continue;
    string k = a.substr(0, eq), v = a.substr(eq + 1);
    if (k == "n") P.n = atol(v.c_str());
    else if (k == "d") P.d = atol(v.c_str());
    else if (k == "q") P.q = atoi(v.c_str());
    else if (k == "k") P.k = atoi(v.c_str());
    else if (k == "ratio") P.ratio = atof(v.c_str());
    else if (k == "wfrac") P.wfrac = atof(v.c_str());
    else if (k == "damp") P.damp = atof(v.c_str());
    else if (k == "dscale") P.dscale = atof(v.c_str());
    else if (k == "matrix") P.matrix = v;
    else if (k == "iters") P.iters = atoi(v.c_str());
    else if (k == "trials") P.trials = atoi(v.c_str());
    else if (k == "threads") P.threads = atoi(v.c_str());
    else if (k == "verbose") P.verbose = atoi(v.c_str());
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
    th.emplace_back([&]() {
      for (;;) {
        int i = next++;
        if (i >= P.trials) break;
        u64 s = P.seed * 1000003ULL + i * 7919ULL + 12345;
        res[i] = run_trial(P, s);
      }
    });
  for (auto &t : th) t.join();
  int ok = 0, silent = 0, osd90 = 0, osd90e = 0, osd50 = 0;
  double its = 0, wrong = 0, o90 = 0, o90e = 0, o50 = 0, o90f = 0, bit = 0;
  for (auto &r : res) {
    ok += r.ok; silent += r.silent; its += r.iters; wrong += r.wrong;
    osd90 += (r.out90 == 0); osd90e += (r.out90e == 0); osd50 += (r.out50 == 0);
    o90 += r.out90; o90e += r.out90e; o50 += r.out50; o90f += r.out90_final; bit += r.best_it;
  }
  const long l = llround(P.ratio * P.d);
  double lb = lchoose(P.n, P.d) / log(2.0);
  double cost = l * log2((double)P.q) + 64;
  double kavg = P.k;
  if (!P.kdist.empty()) { kavg = 0; for (auto &kd : P.kdist) kavg += kd.first * kd.second; }
  printf("{\"n\":%ld,\"d\":%ld,\"q\":%d,\"kavg\":%.3f,\"ratio\":%.3f,\"matrix\":\"%s\",\"wfrac\":%.3f,\"l\":%ld,"
         "\"trials\":%d,\"ok\":%d,\"silent\":%d,\"avg_iters\":%.1f,\"avg_wrong\":%.1f,"
         "\"osd90_ok\":%d,\"osd90ema_ok\":%d,\"osd50_ok\":%d,\"out90\":%.2f,\"out90ema\":%.2f,\"out50\":%.2f,\"out90_final\":%.2f,\"best_it\":%.1f,"
         "\"cost_bits\":%.0f,\"lb_bits\":%.0f,\"cost_over_lb\":%.4f}\n",
         P.n, P.d, P.q, kavg, P.ratio, P.matrix.c_str(), P.wfrac, l, P.trials, ok, silent,
         its / P.trials, wrong / P.trials, osd90, osd90e, osd50, o90 / P.trials, o90e / P.trials, o50 / P.trials,
         o90f / P.trials, bit / P.trials, cost, lb, cost / lb);
  return 0;
}
