// bsim.cpp -- fast simulator for the one-way binary (mod 2) SetX sketch with spatial coupling.
// Alice sends M*1_A mod 2 raw (l bits) + a 64-bit set hash; Bob decodes x = 1_{B\A} from the
// syndrome y = M x mod 2 with sum-product BP (binary LDPC syndrome decoding, Bernoulli(d/n) prior).
//
// Derived from ../../theory/modq_probe.cpp (q = 2 path). Instance generation and RNG are identical for
// matrix=uniform and matrix=sc (same seeds -> same matrices), and with lazy=0 the decoder
// performs exactly the same floating-point operations as the probe's flooding BP.
//
// Build: g++ -O3 -march=native -std=c++17 -o bsim bsim.cpp -lpthread
// Usage: ./bsim n=101000 d=1000 k=5 ratio=10 matrix=sc wfrac=0.1 trials=16 threads=3 seed=1
//   matrix=uniform | sc (open chain, position s in [0,l-W], rows [s,s+W)) |
//          ring (position s on a ring of l rows, rows s..s+W-1 mod l; a seed region of
//                gfrac*W positions starting at 0 has density reduced by `depth` (1 = empty gap))
//   kdist=4:0.5,8:0.5      irregular column weights (overrides k)
//   seedrows=0.3 seedpos=0.5 seedk=2   extra rows (seedrows*d of them) that only cover elements
//                whose position lies in [0, seedpos*W); each such element gets seedk extra edges
//   lazy=1 eps=1e-4        residual scheduling: a check is recomputed only if some incoming
//                message changed (tanh domain) by > eps since its last update; a variable only if
//                some incoming c2v changed by > eps*100 (LLR domain)
//   iters=3000 damp=0 dscale=1 (prior uses d*dscale)  dest=1 (estimate d from odd-parity rows)
//   decim=0 | N : when BP stalls (no active checks or no progress for `stall` iters), fix the N
//                most reliable undecided variables at the front and continue
//   verbose=1 (trace to stderr)
// Output: one JSON line. cost_bits = (l + seed rows) + 64.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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
  int k = 4;
  double ratio = 10, wfrac = 0.05, damp = 0, dscale = 1.0;
  string matrix = "uniform";
  int iters = 300, trials = 8, threads = 3, verbose = 0;
  u64 seed = 1;
  vector<pair<int, double>> kdist;
  // ring
  double gfrac = 1.0, depth = 1.0;
  // seed rows
  double seedrows = 0, seedpos = 0.5;
  int seedk = 2;
  // scheduling
  int lazy = 0;
  double eps = 1e-4;
  int dest = 0;
  int decim = 0, stall = 50, maxdecim = 200, dmargin = 20, dmode = 1, fast = -1, giveup = 0;
  double clampv = 35, dtau = 30, dfreeze = 25;
};
struct Result {
  bool ok = false, silent = false;
  int iters = 0, decims = 0, tries = 0, badguess = 0;
  long unsat = 0, wrong = 0;
  double work = 0;  // check-edge updates / E  (= equivalent flooding iterations)
  double secs = 0, dhat = 0;
};
static double lchoose(double n, double k) { return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1); }

static Result run_trial(const Params &P, u64 seed) {
  auto t0 = chrono::steady_clock::now();
  Rng rng{seed};
  const long n = P.n, d = P.d;
  const long l = llround(P.ratio * P.d);
  int kmax = P.k;
  for (auto &kd : P.kdist) kmax = max(kmax, kd.first);
  long W = max<long>(kmax, llround(P.wfrac * l));
  if (W > l) W = l;
  const bool sc = (P.matrix == "sc"), ring = (P.matrix == "ring");
  const long Ls = llround(P.seedrows * d);
  const long LT = l + Ls;  // total rows
  const long Sseed = llround(P.seedpos * W);
  const long G = llround(P.gfrac * W);
  vector<long> voff(n + 1, 0);
  vector<int> vbase(n, 0);
  vector<int> vrow;
  vrow.reserve((size_t)n * (kmax + (Ls ? P.seedk : 0)));
  vector<int> tmp(kmax + P.seedk + 1);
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
    if (ring) {
      // density (1-depth) on positions [0,G), 1 on [G,l)
      double lowm = G * (1.0 - P.depth), mass = (l - G) + lowm;
      double u = rng.uni() * mass;
      if (u < lowm) base = (long)(u / (1.0 - P.depth));
      else base = G + (long)(u - lowm);
      if (base >= l) base = l - 1;
      span = W;
    }
    for (int t = 0; t < k; ++t) {
      int r;
      bool dup;
      do {
        r = (int)(base + (long)rng.below(span));
        if (ring && r >= l) r -= (int)l;
        dup = false;
        for (int u = 0; u < t; ++u) if (tmp[u] == r) dup = true;
      } while (dup);
      tmp[t] = r;
      vrow.push_back(r);
    }
    if (Ls > 0 && (sc || ring) && base < Sseed) {
      for (int t = 0; t < P.seedk; ++t) {
        int r;
        bool dup;
        do {
          r = (int)(l + (long)rng.below(Ls));
          dup = false;
          for (int u = 0; u < t; ++u) if (tmp[k + u] == r) dup = true;
        } while (dup);
        tmp[k + t] = r;
        vrow.push_back(r);
      }
    }
    voff[j + 1] = (long)vrow.size();
    vbase[j] = (int)base;
  }
  const long E = (long)vrow.size();
  // relabel variables by position (cache locality; BP results are label-invariant).
  // truth[j] = 1 iff the relabelled variable j is one of the d true elements (original index < d).
  vector<char> truth(n, 0);
  {
    vector<int> perm(n);
    for (long j = 0; j < n; ++j) perm[j] = (int)j;
    stable_sort(perm.begin(), perm.end(), [&](int a, int b) { return vbase[a] < vbase[b]; });
    vector<long> voff2(n + 1, 0);
    vector<int> vrow2;
    vrow2.reserve(E);
    for (long j = 0; j < n; ++j) {
      int o = perm[j];
      for (long e = voff[o]; e < voff[o + 1]; ++e) vrow2.push_back(vrow[e]);
      voff2[j + 1] = (long)vrow2.size();
      truth[j] = o < d;
    }
    voff.swap(voff2);
    vrow.swap(vrow2);
  }
  vector<int> syn(LT, 0);
  for (long j = 0; j < n; ++j)
    if (truth[j]) for (long e = voff[j]; e < voff[j + 1]; ++e) syn[vrow[e]] ^= 1;
  vector<long> coff(LT + 1, 0);
  for (long e = 0; e < E; ++e) coff[vrow[e] + 1]++;
  for (long i = 0; i < LT; ++i) coff[i + 1] += coff[i];
  vector<int> cedge(E);
  {
    vector<long> pos(coff.begin(), coff.end() - 1);
    for (long e = 0; e < E; ++e) cedge[pos[vrow[e]]++] = (int)e;
  }
  vector<int> evar(E);
  for (long j = 0; j < n; ++j)
    for (long e = voff[j]; e < voff[j + 1]; ++e) evar[e] = (int)j;
  Result R;
  // ---- prior: d (scaled), or estimated from the odd-parity rows
  double dp = d * P.dscale;
  if (P.dest) {
    long odd = 0;
    for (long i = 0; i < LT; ++i) odd += syn[i];
    auto f = [&](double p) {
      double s = 0, lg = log1p(-2 * p);
      for (long i = 0; i < LT; ++i) s += 0.5 * (1 - exp((coff[i + 1] - coff[i]) * lg));
      return s;
    };
    double lo = 1e-9, hi = 0.4999;
    for (int it = 0; it < 80; ++it) {
      double mid = 0.5 * (lo + hi);
      if (f(mid) < odd) lo = mid; else hi = mid;
    }
    R.dhat = 0.5 * (lo + hi) * n;
    dp = R.dhat * P.dscale;
  }
  const float L0 = (float)log((n - dp) / dp);
  vector<float> v2c(E, L0), c2v(E, 0.f);
  vector<float> tUsed, cUsed;
  vector<char> hard(n, 0), cact, vdirty;
  vector<int> hs(LT, 0);
  vector<double> tv(E);
  vector<float> totv(n, L0);
  vector<int> clist, clist2, vlist;
  const bool lazy = P.lazy != 0;
  const float teps = (float)P.eps, ceps = (float)(P.eps * 100);
  const float CL = (float)P.clampv;
  vector<char> fixedv(n, 0);  // decimated variables: 0 free, 1 fixed to 0, 2 fixed to 1
  if (lazy) {
    tUsed.assign(E, 0.f);
    cUsed.assign(E, 0.f);
    cact.assign(LT, 1);
    vdirty.assign(n, 0);
    for (long i = 0; i < LT; ++i) clist.push_back((int)i);
  }
  long unsat = 0;
  for (long i = 0; i < LT; ++i) unsat += (syn[i] != 0);
  const float damp = (float)P.damp;
  double work = 0;
  const bool fast = P.fast != 0;
  vector<float> vt;
  if (fast) vt.assign(E, tanhf(0.5f * L0));
  auto check_update = [&](long i) {
    if (fast) {
      double prod = 1.0;
      for (long a = coff[i]; a < coff[i + 1]; ++a) {
        int e = cedge[a];
        double t = vt[e];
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
        float c = (float)log((1 + x) / (1 - x));
        c2v[e] = damp > 0 ? (1 - damp) * c + damp * c2v[e] : c;
      }
      work += coff[i + 1] - coff[i];
      return;
    }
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
    work += coff[i + 1] - coff[i];
  };
  auto var_update = [&](long j, bool lz) {
    float tot = L0;
    for (long e = voff[j]; e < voff[j + 1]; ++e) tot += c2v[e];
    if (fixedv[j]) tot = fixedv[j] == 2 ? -CL : CL;
    for (long e = voff[j]; e < voff[j + 1]; ++e) {
      float v = tot - c2v[e];
      if (fixedv[j]) v = tot;
      if (v > CL) v = CL;
      if (v < -CL) v = -CL;
      v2c[e] = v;
      if (fast) vt[e] = tanhf(0.5f * v);
      if (lz) {
        cUsed[e] = c2v[e];
        float t = fast ? vt[e] : tanhf(0.5f * v);
        if (fabsf(t - tUsed[e]) > teps) {
          int r = vrow[e];
          if (!cact[r]) { cact[r] = 1; clist2.push_back(r); }
        }
      }
    }
    char h = tot < 0;
    if (h != hard[j]) {
      hard[j] = h;
      for (long e = voff[j]; e < voff[j + 1]; ++e) {
        int r = vrow[e];
        hs[r] ^= 1;
        unsat += (hs[r] != syn[r]) ? 1 : -1;
      }
    }
    totv[j] = tot;
  };
  int it = 0;
  bool first = true;
  auto step = [&]() {
    ++it;
    if (!lazy) {
      for (long i = 0; i < LT; ++i) check_update(i);
      for (long j = 0; j < n; ++j) var_update(j, false);
    } else {
      vlist.clear();
      for (int i : clist) {
        cact[i] = 0;
        check_update(i);
        for (long a = coff[i]; a < coff[i + 1]; ++a) {
          int e = cedge[a];
          tUsed[e] = (float)tv[e];
          if (fabsf(c2v[e] - cUsed[e]) > ceps || first) {
            int j = evar[e];
            if (!vdirty[j]) { vdirty[j] = 1; vlist.push_back(j); }
          }
        }
      }
      clist2.clear();
      for (int j : vlist) { vdirty[j] = 0; var_update(j, true); }
      clist.swap(clist2);
    }
    first = false;
    if (P.verbose >= 1 && (it % 50 == 0 || unsat == 0)) {
      long wrong = 0;
      for (long j = 0; j < n; ++j) wrong += (hard[j] != truth[j]);
      fprintf(stderr, "it %d unsat %ld wrong %ld active %zu work %.1f\n", it, unsat, wrong,
              lazy ? clist.size() : (size_t)LT, work / E);
    }
  };
  // run BP until success, iteration budget, convergence (lazy: no active checks) or `stallit`
  // iterations without a new minimum of the unsatisfied-check count; returns the minimum seen
  auto bp = [&](int stallit) -> long {
    long best = unsat;
    int bit = it;
    while (it < P.iters) {
      step();
      if (unsat < best) { best = unsat; bit = it; }
      if (unsat == 0) break;
      if (lazy && clist.empty()) break;
      if (stallit > 0 && it - bit >= stallit) break;
    }
    return best;
  };
  auto activate_var = [&](int j) {
    clist2.clear();
    var_update(j, lazy);
    if (lazy) {
      for (long e = voff[j]; e < voff[j + 1]; ++e) {
        int r = vrow[e];
        if (!cact[r]) { cact[r] = 1; clist2.push_back(r); }
      }
      clist.insert(clist.end(), clist2.begin(), clist2.end());
      clist2.clear();
    }
  };
  bp(P.giveup);
  if (P.decim > 0 && unsat > 0) {
    // BP-guided guessing with backtracking at the stalled front: guess the free variable adjacent
    // to an unsatisfied check with the smallest LLR (most likely 1) as 1, run BP to the next stall;
    // keep the guess if the minimum unsatisfied count dropped by > dmargin, else restore the
    // snapshot and try the next candidate (at most decim candidates per stall).
    vector<char> tried(n, 0);
    while (unsat > 0 && it < P.iters && R.decims < P.maxdecim) {
      vector<pair<float, int>> cand;
      // dmode 2: fronts of an open chain = 5th smallest / 5th largest unsatisfied row
      auto fronts = [&](long &rl, long &rr) {
        long c = 0;
        rl = l; rr = -1;
        for (long i = 0; i < l; ++i) if (hs[i] != syn[i] && ++c == 5) { rl = i; break; }
        c = 0;
        for (long i = l - 1; i >= 0; --i) if (hs[i] != syn[i] && ++c == 5) { rr = i; break; }
      };
      long rl0 = 0, rr0 = 0;
      fronts(rl0, rr0);
      const long band = max<long>(1, W / 2);
      for (long i = 0; i < LT; ++i)
        if (hs[i] != syn[i] && (P.dmode != 2 || (i >= rl0 && i < rl0 + band) || (i <= rr0 && i > rr0 - band)))
          for (long a = coff[i]; a < coff[i + 1]; ++a) {
            int j = evar[cedge[a]];
            if (!fixedv[j] && !tried[j] && !hard[j]) { tried[j] = 2; cand.push_back({totv[j], j}); }
          }
      for (auto &c : cand) tried[c.second] = 0;
      if (cand.empty()) break;
      size_t m = min<size_t>(cand.size(), (size_t)P.decim);
      partial_sort(cand.begin(), cand.begin() + m, cand.end());
      const long U0 = unsat;
      auto frozen = [&]() { long f = 0; for (long j = 0; j < n; ++j) f += fabsf(totv[j]) >= P.dfreeze; return f; };
      const long F0 = frozen();
      if (P.verbose >= 1) {
        int th = 0;
        for (size_t c = 0; c < m; ++c) th += truth[cand[c].second];
        fprintf(stderr, "stall it %d unsat %ld frozen %ld: %zu candidates, %d of top %zu true\n", it, U0, F0, cand.size(), th, m);
        // ranking diagnostic for a GE finish on the residual: unknowns = non-frozen variables,
        // residual rows = rows touching an unknown; how many true unknowns rank outside the
        // c * (#residual rows) smallest LLRs?
        vector<char> rr(LT, 0);
        vector<float> uv;
        long nu = 0, tu = 0, nr = 0;
        for (long j = 0; j < n; ++j)
          if (fabsf(totv[j]) < P.dfreeze) {
            ++nu; tu += truth[j]; uv.push_back(totv[j]);
            for (long e = voff[j]; e < voff[j + 1]; ++e) rr[vrow[e]] = 1;
          }
        for (long i = 0; i < LT; ++i) nr += rr[i];
        for (double c : {0.5, 0.9}) {
          long K = (long)(c * nr);
          long out = 0;
          if (K < (long)uv.size()) {
            vector<float> tmpv = uv;
            nth_element(tmpv.begin(), tmpv.begin() + K, tmpv.end());
            float tau = tmpv[K];
            for (long j = 0; j < n; ++j) if (truth[j] && fabsf(totv[j]) < P.dfreeze && totv[j] >= tau) ++out;
          }
          fprintf(stderr, "  residual: unknowns %ld (true %ld), rows %ld; true outside top %.1f*rows: %ld\n", nu, tu, nr, c, out);
        }
      }
      // snapshot
      auto s_v2c = v2c, s_c2v = c2v, s_vt = vt, s_tU = tUsed, s_cU = cUsed, s_tot = totv;
      auto s_hard = hard, s_cact = cact, s_fix = fixedv;
      auto s_hs = hs;
      auto s_clist = clist;
      bool accepted = false;
      for (size_t c = 0; c < m && it < P.iters; ++c) {
        int j = cand[c].second;
        R.tries++;
        fixedv[j] = 2;
        activate_var(j);
        bp(P.stall);
        long best;
        bool acc;
        if (P.dmode == 2) {
          long rl, rr;
          fronts(rl, rr);
          best = max(rl - rl0, rr0 - rr);
          acc = best >= P.dmargin;
          if (P.verbose >= 2) fprintf(stderr, "  try %d (truth %d, llr %.2f): fronts %ld,%ld -> %ld,%ld\n", j, truth[j], cand[c].first, rl0, rr0, rl, rr);
        } else {
          best = frozen();
          acc = best > F0 + P.dmargin;
        }
        if (acc || unsat == 0) {
          accepted = true;
          R.decims++;
          R.badguess += !truth[j];
          if (P.verbose >= 1) fprintf(stderr, "guess %d accepted (truth %d) frozen %ld -> %ld unsat %ld -> %ld, it %d\n", j, truth[j], F0, best, U0, unsat, it);
          break;
        }
        tried[j] = 1;
        v2c = s_v2c; c2v = s_c2v; vt = s_vt; tUsed = s_tU; cUsed = s_cU; totv = s_tot;
        hard = s_hard; cact = s_cact; fixedv = s_fix; hs = s_hs; clist = s_clist; unsat = U0;
      }
      if (!accepted) break;
      std::fill(tried.begin(), tried.end(), 0);
      if (unsat > 0) bp(P.giveup);
    }
  }
  long wrong = 0;
  for (long j = 0; j < n; ++j) wrong += (hard[j] != truth[j]);
  if (P.verbose >= 2) {  // spatial error profile: 40 bins over position-sorted variables
    const int NB = 40;
    fprintf(stderr, "profile wrong/true per bin:");
    for (int b = 0; b < NB; ++b) {
      long w0 = 0, t0 = 0;
      for (long j = n * b / NB; j < n * (b + 1) / NB; ++j) { w0 += hard[j] != truth[j]; t0 += truth[j]; }
      fprintf(stderr, " %ld/%ld", w0, t0);
    }
    fprintf(stderr, "\n");
  }
  R.iters = it;
  R.unsat = unsat;
  R.wrong = wrong;
  R.work = work / E;
  R.ok = (unsat == 0 && wrong == 0);
  R.silent = (unsat == 0 && wrong != 0);
  R.secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  return R;
}

int main(int argc, char **argv) {
  Params P;
  string tag;
  for (int i = 1; i < argc; ++i) {
    string a = argv[i];
    size_t eq = a.find('=');
    if (eq == string::npos) continue;
    string k = a.substr(0, eq), v = a.substr(eq + 1);
    if (k == "n") P.n = atol(v.c_str());
    else if (k == "d") P.d = atol(v.c_str());
    else if (k == "k") P.k = atoi(v.c_str());
    else if (k == "q") { if (atoi(v.c_str()) != 2) { fprintf(stderr, "bsim: q=2 only\n"); return 1; } }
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
    else if (k == "gfrac") P.gfrac = atof(v.c_str());
    else if (k == "depth") P.depth = atof(v.c_str());
    else if (k == "seedrows") P.seedrows = atof(v.c_str());
    else if (k == "seedpos") P.seedpos = atof(v.c_str());
    else if (k == "seedk") P.seedk = atoi(v.c_str());
    else if (k == "lazy") P.lazy = atoi(v.c_str());
    else if (k == "eps") P.eps = atof(v.c_str());
    else if (k == "dest") P.dest = atoi(v.c_str());
    else if (k == "decim") P.decim = atoi(v.c_str());
    else if (k == "stall") P.stall = atoi(v.c_str());
    else if (k == "maxdecim") P.maxdecim = atoi(v.c_str());
    else if (k == "fast") P.fast = atoi(v.c_str());
    else if (k == "dmargin") P.dmargin = atoi(v.c_str());
    else if (k == "dmode") P.dmode = atoi(v.c_str());
    else if (k == "dfreeze") P.dfreeze = atof(v.c_str());
    else if (k == "dtau") P.dtau = atof(v.c_str());
    else if (k == "giveup") P.giveup = atoi(v.c_str());
    else if (k == "tag") tag = v;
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
    } else { fprintf(stderr, "bsim: unknown arg %s\n", k.c_str()); return 1; }
  }
  if (P.fast < 0) P.fast = P.lazy;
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
  int ok = 0, silent = 0;
  double its = 0, wrong = 0, work = 0, secs = 0, maxit = 0, dh = 0, dec = 0, tries = 0, bad = 0;
  string itl, okl;
  for (auto &r : res) {
    ok += r.ok; silent += r.silent; its += r.iters; wrong += r.wrong; work += r.work; secs += r.secs;
    maxit = max(maxit, (double)r.iters); dh += r.dhat; dec += r.decims; tries += r.tries; bad += r.badguess;
    itl += (itl.empty() ? "" : ",") + to_string(r.iters);
    okl += r.ok ? '1' : (r.silent ? 'S' : '0');
  }
  const long l = llround(P.ratio * P.d);
  const long Ls = llround(P.seedrows * P.d);
  double lb = lchoose(P.n, P.d) / log(2.0);
  double cost = (l + Ls) + 64;
  double kavg = P.k;
  if (!P.kdist.empty()) { kavg = 0; for (auto &kd : P.kdist) kavg += kd.first * kd.second; }
  string kd;
  for (auto &x : P.kdist) kd += (kd.empty() ? "" : ",") + to_string(x.first) + ":" + to_string(x.second).substr(0, 5);
  printf("{\"tag\":\"%s\",\"n\":%ld,\"d\":%ld,\"k\":%d,\"kdist\":\"%s\",\"kavg\":%.3f,\"ratio\":%.3f,\"matrix\":\"%s\",\"wfrac\":%.3f,"
         "\"gfrac\":%.3f,\"depth\":%.3f,\"seedrows\":%.3f,\"seedpos\":%.3f,\"seedk\":%d,\"l\":%ld,\"ltot\":%ld,"
         "\"lazy\":%d,\"fast\":%d,\"giveup\":%d,\"eps\":%g,\"damp\":%.2f,\"dscale\":%.3f,\"dest\":%d,\"decim\":%d,\"iters_max\":%d,\"seed\":%llu,"
         "\"trials\":%d,\"ok\":%d,\"silent\":%d,\"res\":\"%s\",\"avg_iters\":%.1f,\"max_iters\":%.0f,\"avg_wrong\":%.1f,"
         "\"avg_work\":%.1f,\"avg_secs\":%.2f,\"avg_dhat\":%.1f,\"avg_decims\":%.1f,\"avg_tries\":%.1f,\"bad_guesses\":%.0f,\"iters_list\":[%s],"
         "\"cost_bits\":%.0f,\"lb_bits\":%.0f,\"cost_over_lb\":%.4f}\n",
         tag.c_str(), P.n, P.d, P.k, kd.c_str(), kavg, P.ratio, P.matrix.c_str(), P.wfrac, P.gfrac, P.depth, P.seedrows,
         P.seedpos, P.seedk, l, l + Ls, P.lazy, P.fast, P.giveup, P.eps, P.damp, P.dscale, P.dest, P.decim, P.iters,
         (unsigned long long)P.seed, P.trials, ok, silent, okl.c_str(), its / P.trials, maxit, wrong / P.trials,
         work / P.trials, secs / P.trials, dh / P.trials, dec / P.trials, tries / P.trials, bad, itl.c_str(), cost, lb, cost / lb);
  return 0;
}
