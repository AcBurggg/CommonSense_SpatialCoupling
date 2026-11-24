// de.cpp -- population-dynamics (sampled) density evolution for modulus-aware sum-product BP on
// the one-way sketch y = M x mod q, x in {0,1}^n i.i.d. Bernoulli(p = 1/nd), M with a left (column)
// degree distribution and Poisson right (row) degrees (rows hashed). q = 0 means q = infinity
// (integer counters). Messages are LLRs L = log P(x=0)/P(x=1), tracked separately for edges whose
// variable is 0 ("false") and 1 ("true") -- the planted / Nishimori setting.
//
// Modes
//   mode=run     one DE run at ratio r = l/d; prints per-iteration error if verbose
//   mode=thr     bisection for the BP threshold in r (uniform ensemble)
//   mode=bethe   run to the BP fixed point and evaluate the Bethe (RS) conditional entropy
//                H(X|Y)/d; its zero crossing estimates the MAP threshold
//   mode=bsc     validation: right-regular check degree rdeg, bisect p (BSC / Bernoulli source)
//   mode=sc      spatially coupled chain (see below), run at r (total rows / d)
//   mode=scthr   bisection for the coupled threshold
//
// Spatially coupled chain (discretised version of modq_probe matrix=sc): R row blocks, window w
// blocks (wfrac = w/R), variable blocks s = 0..R-w uniform; a variable at block s puts its k edges
// uniformly in row blocks s..s+w-1. Row block i load lambda_i = (kbar/r) (R/V) (c_i/w) per true
// element, c_i = number of variable blocks covering i, V = R-w+1.
//
// Parameters (key=value): q k kdist=3:0.5,6:0.5 nd=101 r=10 N=100000 iters=2000 seed=1
//   lo hi tol (bisection), w=8 wfrac=0.1 Nb=4000 (coupled), clip=40 target=1e-7 verbose=0
// Build: g++ -O3 -march=native -std=c++17 -o de de.cpp
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
using namespace std;
typedef uint64_t u64;
struct Rng {
  u64 s;
  inline u64 next() {
    u64 z = (s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  inline u64 below(u64 n) { return (u64)(((__uint128_t)next() * n) >> 64); }
  inline double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};
// sampler for a discrete distribution by CDF table (inverse transform with guide table)
struct Disc {
  vector<double> cdf;
  vector<int> guide;
  void init(const vector<double> &pmf) {
    cdf.resize(pmf.size());
    double a = 0;
    for (size_t i = 0; i < pmf.size(); ++i) { a += pmf[i]; cdf[i] = a; }
    for (auto &c : cdf) c /= a;
    cdf.back() = 1.0 + 1e-12;
    int G = (int)pmf.size() * 4 + 16;
    guide.resize(G);
    size_t j = 0;
    for (int g = 0; g < G; ++g) {
      double u = (double)g / G;
      while (cdf[j] <= u) ++j;
      guide[g] = (int)j;
    }
  }
  void poisson(double lam) {
    int M = (int)(lam + 12 * sqrt(lam) + 30);
    vector<double> pm(M + 1);
    double lp = -lam;
    for (int m = 0; m <= M; ++m) { if (m) lp += log(lam) - log((double)m); pm[m] = exp(lp); }
    init(pm);
  }
  inline int sample(Rng &R) const {
    double u = R.uni();
    size_t j = guide[(size_t)(u * guide.size())];
    while (cdf[j] <= u) ++j;
    return (int)j;
  }
};

struct P {
  int q = 2;
  double nd = 101, r = 10;
  vector<int> deg;
  vector<double> fnode;
  int N = 100000, iters = 2000, verbose = 0, rdeg = 0;
  u64 seed = 1;
  double lo = 2, hi = 20, tol = 0.01, clip = 300, target = 1e-7;
  int w = 8, Nb = 4000, stall = 300;
  double noise = 0;  // two-way: a/b (other party's unknown elements per own unknown), q = 0 only
  int genie = 0;     // 1: initialise messages at the truth (finds the upper fixed point)
  double wfrac = 0.1;
  string mode = "thr";
} PR;

static double kbar() { double a = 0; for (size_t i = 0; i < PR.deg.size(); ++i) a += PR.deg[i] * PR.fnode[i]; return a; }

// population of variable->check messages: LLR and derived probabilities
struct VPop {
  vector<double> L, p0, p1;
  void resize(size_t n, double L0) { L.assign(n, L0); p0.resize(n); p1.resize(n); for (size_t i = 0; i < n; ++i) set(i, L0); }
  inline void set(size_t i, double v) {
    L[i] = v;
    if (v >= 0) { double e = exp(-v); p1[i] = e / (1 + e); p0[i] = 1 / (1 + e); }
    else { double e = exp(v); p0[i] = e / (1 + e); p1[i] = 1 / (1 + e); }
  }
};

// Check-to-variable message (LLR) toward a variable of value x, given the sampled other
// neighbours (index lists into the true/false populations, through accessor functions).
// dist[] scratch. Returns clipped LLR.
struct CheckEval {
  int q;
  double clip;
  vector<double> dist, nd_;
  vector<double> npmf;  // two-way: pmf of the other party's Poisson noise per row (empty = none)
  // Two-way (integer counters): observed y = x + S - Nz, Nz ~ npmf. Message toward x:
  // log sum_m pi(m) P(S = y + m) / sum_m pi(m) P(S = y - 1 + m).
  double msg_noisy(int yobs, const double *a0, const double *a1, int cnt) {
    int Mn = (int)npmf.size() - 1;
    int top = yobs + Mn;
    if (top < 0) return 0;
    dist.assign(top + 1, 0.0);
    dist[0] = 1;
    int cur = 0;
    double scale = 0;  // log of accumulated rescaling (irrelevant for ratios)
    for (int j = 0; j < cnt; ++j) {
      int nt = min(cur + 1, top);
      for (int s = nt; s >= 1; --s) dist[s] = dist[s] * a0[j] + dist[s - 1] * a1[j];
      dist[0] *= a0[j];
      cur = nt;
      double m = 0;
      for (int s = 0; s <= cur; ++s) m = max(m, dist[s]);
      if (m > 0 && m < 1e-150) { for (int s = 0; s <= cur; ++s) dist[s] *= 1e150; scale += 1; }
    }
    double num = 0, den = 0;
    for (int m = 0; m <= Mn; ++m) {
      int i0 = yobs + m, i1 = yobs - 1 + m;
      if (i0 >= 0 && i0 <= top) num += npmf[m] * dist[i0];
      if (i1 >= 0 && i1 <= top) den += npmf[m] * dist[i1];
    }
    if (num <= 0 && den <= 0) return 0;
    if (num < 1e-300) num = 1e-300;
    if (den < 1e-300) den = 1e-300;
    double c = log(num / den);
    return c > clip ? clip : (c < -clip ? -clip : c);
  }
  // neighbours given as arrays of (p0,p1) pairs
  double msg(int x, int T, const double *a0, const double *a1, int cnt) {
    // a0/a1: probabilities of 0/1 for each of cnt other neighbours; T = number of true others
    if (q == 2) {
      double prod = 1.0;
      for (int j = 0; j < cnt; ++j) prod *= (a0[j] - a1[j]);
      int y = (x + T) & 1;
      // P(S = y) / P(S = y-1)
      double num = 1 + (y ? -prod : prod), den = 1 - (y ? -prod : prod);
      if (num < 1e-300) num = 1e-300;
      if (den < 1e-300) den = 1e-300;
      double c = log(num / den);
      return c > clip ? clip : (c < -clip ? -clip : c);
    }
    if (q == 0) {
      int y = x + T;
      if (y == 0) return clip;  // S = -1 impossible: variable must be 0
      dist.assign(y + 1, 0.0);
      dist[0] = 1;
      int top = 0;
      for (int j = 0; j < cnt; ++j) {
        double b0 = a0[j], b1 = a1[j];
        int nt = min(top + 1, y);
        for (int s = nt; s >= 1; --s) dist[s] = dist[s] * b0 + dist[s - 1] * b1;
        dist[0] *= b0;
        top = nt;
        // renormalise occasionally against underflow
        {
          double m = 0; for (int s = 0; s <= top; ++s) m = max(m, dist[s]);
          if (m > 0 && m < 1e-150) for (int s = 0; s <= top; ++s) dist[s] *= 1e150;
        }
      }
      double num = dist[y], den = dist[y - 1];
      if (num <= 0 && den <= 0) return 0;
      if (num < 1e-300) num = 1e-300;
      if (den < 1e-300) den = 1e-300;
      double c = log(num / den);
      return c > clip ? clip : (c < -clip ? -clip : c);
    }
    dist.assign(q, 0.0);
    nd_.resize(q);
    dist[0] = 1;
    for (int j = 0; j < cnt; ++j) {
      double b0 = a0[j], b1 = a1[j];
      double last = dist[q - 1];
      for (int s = q - 1; s >= 1; --s) dist[s] = dist[s] * b0 + dist[s - 1] * b1;
      dist[0] = dist[0] * b0 + last * b1;
    }
    int y = (x + T) % q, y1 = (y + q - 1) % q;
    double num = dist[y], den = dist[y1];
    if (num < 1e-300) num = 1e-300;
    if (den < 1e-300) den = 1e-300;
    double c = log(num / den);
    return c > clip ? clip : (c < -clip ? -clip : c);
  }
  // probability that the sum is = y (mod q) : Z_a for Bethe
  double prob(int y, const double *a0, const double *a1, int cnt) {
    if (q == 2) {
      double prod = 1.0;
      for (int j = 0; j < cnt; ++j) prod *= (a0[j] - a1[j]);
      return 0.5 * (1 + ((y & 1) ? -prod : prod));
    }
    int Q = q ? q : y + 1;
    dist.assign(Q, 0.0);
    dist[0] = 1;
    for (int j = 0; j < cnt; ++j) {
      double b0 = a0[j], b1 = a1[j];
      double last = dist[Q - 1];
      for (int s = Q - 1; s >= 1; --s) dist[s] = dist[s] * b0 + dist[s - 1] * b1;
      dist[0] = dist[0] * b0 + (q ? last * b1 : 0.0);
    }
    return dist[q ? y % q : y];
  }
};

// ------------------------------------------------------------------ uniform ensemble
struct Uniform {
  double p, L0, lamT, lamF, kb;
  Disc Dedge, Dnode;
  VPop V[2];
  vector<double> C[2];
  CheckEval CE;
  vector<double> a0, a1;
  Rng R;
  // ---- Nishimori-projected sampling of check neighbours.
  // Plain two-population DE (types fixed, messages drawn from V0 / V1) is unstable for integer
  // and large-q counters: finite-population errors break the Nishimori symmetry
  // E1[sig(c)] = E0[sig(-c)] and grow geometrically (the run then collapses into a period-2
  // orbit). Instead, a check's other neighbours are drawn from the MIXTURE p V1 + (1-p) V0 and
  // each neighbour's value is re-sampled from its own message posterior t ~ Bernoulli(p1).
  // y = x + sum t. By construction every check message is then an exact likelihood ratio for
  // the generated (y, beliefs), so the symmetry holds exactly; in the infinite-population limit
  // this is the same recursion.
  // Poisson thinning: neighbours whose message is numerically certain-0 (p1 <= 1e-15) add nothing
  // to the sum and are not sampled: count ~ Poisson(lam_all * phi), phi = soft mass of the mixture.
  vector<int> soft[2];
  double phi = 1, wsoft1 = 0;  // wsoft1 = P(soft neighbour comes from V1)
  Disc Dall;
  double lamAll = 0;
  void rethin() {
    for (int t = 0; t < 2; ++t) {
      soft[t].clear();
      for (int i = 0; i < PR.N; ++i) if (V[t].p1[i] > 1e-15) soft[t].push_back(i);
      if (soft[t].empty()) soft[t].push_back(0);
    }
    double f0 = (double)soft[0].size() / PR.N, f1 = (double)soft[1].size() / PR.N;
    phi = p * f1 + (1 - p) * f0;
    wsoft1 = p * f1 / phi;
    if (PR.rdeg == 0) Dall.poisson(max(lamAll * phi, 1e-9));
  }
  // fill a0/a1 with cnt sampled soft neighbours; returns sum of re-sampled values
  inline int fill(int cnt) {
    if (cnt > (int)a0.size()) { a0.resize(cnt); a1.resize(cnt); }
    int s = 0;
    for (int j = 0; j < cnt; ++j) {
      int t;
      size_t i;
      if (PR.rdeg) { t = R.uni() < p; i = R.below(PR.N); }
      else { t = R.uni() < wsoft1; i = soft[t][R.below(soft[t].size())]; }
      a0[j] = V[t].p0[i]; a1[j] = V[t].p1[i];
      s += R.uni() < a1[j];
    }
    return s;
  }
  int iters_done = 0;
  double err = 1;
  void init(double r, u64 seed) {
    R.s = seed * 0x1234567ULL + 99;
    p = 1.0 / PR.nd;
    L0 = log((1 - p) / p);
    kb = kbar();
    lamT = kb / r;
    lamF = kb * (PR.nd - 1) / r;
    lamAll = lamT + lamF;
    vector<double> fe(PR.deg.back() + 1, 0.0), fn(PR.deg.back() + 1, 0.0);
    for (size_t i = 0; i < PR.deg.size(); ++i) { fe[PR.deg[i]] += PR.deg[i] * PR.fnode[i]; fn[PR.deg[i]] += PR.fnode[i]; }
    Dedge.init(fe);
    Dnode.init(fn);
    for (int t = 0; t < 2; ++t) { V[t].resize(PR.N, L0); C[t].assign(PR.N, 0.0); }
    if (PR.genie) for (int t = 0; t < 2; ++t) for (int i = 0; i < PR.N; ++i) V[t].set(i, t ? -30.0 : 30.0);  // start from (near-)perfect knowledge
    a0.resize(4096);
    a1.resize(4096);
    rethin();
    CE.q = PR.q;
    CE.clip = PR.clip;
    if (PR.noise > 0) {
      double la = PR.noise * kb / r;
      DN.poisson(la);
      int M = (int)(la + 12 * sqrt(la) + 30);
      CE.npmf.resize(M + 1);
      double lp = -la;
      for (int m = 0; m <= M; ++m) { if (m) lp += log(la) - log((double)m); CE.npmf[m] = exp(lp); }
    }
  }
  Disc DN;  // two-way noise sampler
  double check_msg(int x) {
    int cnt = PR.rdeg ? PR.rdeg - 1 : Dall.sample(R);
    int S = fill(cnt);
    if (PR.noise > 0) { int Nz = DN.sample(R); return CE.msg_noisy(x + S - Nz, a0.data(), a1.data(), cnt); }
    return CE.msg(x, S, a0.data(), a1.data(), cnt);
  }
  // hard-decision errors with the full posterior (node perspective): misses per true element,
  // false positives per true element
  void hard_errors(int M, double &miss, double &fp) {
    double e[2] = {0, 0};
    for (int x = 0; x < 2; ++x)
      for (int m = 0; m < M; ++m) {
        int D = Dnode.sample(R);
        double L = L0;
        for (int j = 0; j < D; ++j) L += C[x][R.below(PR.N)];
        e[x] += x ? (L > 0) : (L < 0);
      }
    miss = e[1] / M; fp = e[0] / M * (PR.nd - 1);
  }
  double iterate() {
    for (int x = 0; x < 2; ++x)
      for (int i = 0; i < PR.N; ++i) C[x][i] = check_msg(x);
    double e[2] = {0, 0};
    for (int x = 0; x < 2; ++x)
      for (int i = 0; i < PR.N; ++i) {
        int D = Dedge.sample(R);
        double L = L0;
        for (int j = 0; j < D - 1; ++j) L += C[x][R.below(PR.N)];
        L = L > PR.clip ? PR.clip : (L < -PR.clip ? -PR.clip : L);
        V[x].set(i, L);
        e[x] += x ? V[x].p0[i] : V[x].p1[i];
      }
    rethin();
    if (PR.verbose >= 2) {
      double m0 = 0, m1 = 0;
      for (int i = 0; i < PR.N; ++i) { m0 += V[0].L[i]; m1 += V[1].L[i]; }
      double c0 = 0, c1 = 0;
      for (int i = 0; i < PR.N; ++i) { c0 += C[0][i]; c1 += C[1][i]; }
      // consistency (symmetry) test for exact likelihood messages: E1[sigma(c)] == E0[sigma(-c)]
      double s1 = 0, s0 = 0;
      for (int i = 0; i < PR.N; ++i) { s1 += 1 / (1 + exp(-C[1][i])); s0 += 1 / (1 + exp(C[0][i])); }
      fprintf(stderr, "   symmetry E1[sig(c)] %.5e  E0[sig(-c)] %.5e\n", s1 / PR.N, s0 / PR.N);
      fprintf(stderr, "   e1 %.4e e0 %.4e  meanL v0 %.3f v1 %.3f  meanC c0 %.3f c1 %.3f\n", e[1] / PR.N, e[0] / PR.N, m0 / PR.N, m1 / PR.N, c0 / PR.N, c1 / PR.N);
    }
    // expected number of wrong extrinsic decisions per element of B\A
    return (e[1] + (PR.nd - 1) * e[0]) / PR.N;
  }
  // returns true on success; iters_done set
  bool run() {
    double best = 1e300;
    int bestit = 0;
    for (int it = 1; it <= PR.iters; ++it) {
      err = iterate();
      iters_done = it;
      if (PR.verbose) fprintf(stderr, "it %d err %.3e\n", it, err);
      if (err < PR.target) return true;
      if (err < 0.99 * best) { best = err; bestit = it; }
      if (it - bestit > PR.stall) return false;
    }
    return false;
  }
  // Bethe conditional entropy per element of B\A, in bits, at the current populations
  double bethe(int M) {
    double sZi = 0, sZa = 0, sZia = 0;
    double lp = log(p), lq = log(1 - p);
    for (int m = 0; m < M; ++m) {
      // variable node (node perspective)
      int x = R.uni() < p;
      int D = Dnode.sample(R);
      double s0 = lq, s1 = lp;
      for (int j = 0; j < D; ++j) {
        double c = C[x][R.below(PR.N)];
        // normalised check message: m(0) = 1/(1+e^-c), m(1) = 1/(1+e^c)
        s0 -= (c > 0) ? log1p(exp(-c)) : (-c + log1p(exp(c)));
        s1 -= (c > 0) ? (c + log1p(exp(-c))) : log1p(exp(c));
      }
      double mx = max(s0, s1);
      sZi += mx + log(exp(s0 - mx) + exp(s1 - mx));
      // edge
      {
        int xe = R.uni() < p;
        size_t i = R.below(PR.N);
        double c = C[xe][R.below(PR.N)];
        double m0 = 1 / (1 + exp(-c)), m1 = 1 / (1 + exp(c));
        double z = V[xe].p0[i] * m0 + V[xe].p1[i] * m1;
        sZia += log(max(z, 1e-300));
      }
    }
    for (int m = 0; m < M; ++m) {
      // check node (node perspective; for Poisson rows the same law as the edge perspective)
      int cnt = PR.rdeg ? PR.rdeg : Dall.sample(R);
      int S = fill(cnt);
      double z = CE.prob(S, a0.data(), a1.data(), cnt);
      sZa += log(max(z, 1e-300));
    }
    double Ezi = sZi / M, Eza = sZa / M, Ezia = sZia / M;
    double rows_per_var = PR.rdeg ? kb / PR.rdeg : (kb / lamF) * (PR.nd - 1) / PR.nd;  // l/n
    double logZ_per_n = Ezi + rows_per_var * Eza - kb * Ezia;
    double HX = -(p * log(p) + (1 - p) * log(1 - p));
    return (HX + logZ_per_n) * PR.nd / log(2.0);  // bits per element of B\A
  }
};

// ------------------------------------------------------------------ coupled chain
struct Coupled {
  int R_, w, Vb;
  double p, L0, kb;
  vector<double> lamAllRow;  // per row block: mean number of other neighbours (all types)
  vector<Disc> Drow;         // per row block, rebuilt each iteration: Poisson(lamAll * soft mass)
  vector<vector<int>> soft[2];  // per variable block: indices with p1 > 1e-15
  vector<double> phis, w1s;     // per variable block: soft mass of mixture, P(soft from V1)
  vector<int> covlo, covhi;
  Disc Dedge;
  vector<VPop> V[2];     // per variable block
  vector<vector<double>> C[2];  // per row block
  vector<double> berr;   // per variable block, expected wrong per variable (prior weighted)
  vector<char> vdone, cdone;
  CheckEval CE;
  vector<double> a0, a1;
  Rng Rn;
  int Nb;
  void init(double r, u64 seed) {
    Rn.s = seed * 0x7654321ULL + 7;
    w = PR.w;
    R_ = (int)llround(w / PR.wfrac);
    Vb = R_ - w + 1;
    Nb = PR.Nb;
    p = 1.0 / PR.nd;
    L0 = log((1 - p) / p);
    kb = kbar();
    covlo.resize(R_); covhi.resize(R_); lamAllRow.resize(R_); Drow.resize(R_);
    for (int i = 0; i < R_; ++i) {
      covlo[i] = max(0, i - w + 1);
      covhi[i] = min(i, Vb - 1);
      int c = covhi[i] - covlo[i] + 1;
      double lamT = (kb / r) * ((double)R_ / Vb) * ((double)c / w);
      lamAllRow[i] = lamT * PR.nd;
    }
    vector<double> fe(PR.deg.back() + 1, 0.0);
    for (size_t i = 0; i < PR.deg.size(); ++i) fe[PR.deg[i]] += PR.deg[i] * PR.fnode[i];
    Dedge.init(fe);
    for (int t = 0; t < 2; ++t) {
      V[t].resize(Vb);
      for (auto &v : V[t]) v.resize(Nb, L0);
      C[t].assign(R_, vector<double>(Nb, 0.0));
    }
    berr.assign(Vb, 1.0);
    vdone.assign(Vb, 0);
    cdone.assign(R_, 0);
    CE.q = PR.q; CE.clip = PR.clip;
    a0.resize(4096); a1.resize(4096);
    for (int t = 0; t < 2; ++t) soft[t].assign(Vb, vector<int>());
    phis.assign(Vb, 1.0); w1s.assign(Vb, p);
    rethin();
  }
  // Nishimori-projected, thinned neighbour sampling (see Uniform)
  void rethin() {
    for (int s = 0; s < Vb; ++s) {
      for (int t = 0; t < 2; ++t) {
        soft[t][s].clear();
        for (int m = 0; m < Nb; ++m) if (V[t][s].p1[m] > 1e-15) soft[t][s].push_back(m);
        if (soft[t][s].empty()) soft[t][s].push_back(0);
      }
      double f0 = (double)soft[0][s].size() / Nb, f1 = (double)soft[1][s].size() / Nb;
      phis[s] = p * f1 + (1 - p) * f0;
      w1s[s] = p * f1 / phis[s];
    }
    for (int i = 0; i < R_; ++i) {
      double a = 0;
      for (int s = covlo[i]; s <= covhi[i]; ++s) a += phis[s];
      Drow[i].poisson(max(lamAllRow[i] * a / (covhi[i] - covlo[i] + 1), 1e-9));
    }
  }
  // one flooding iteration; returns total expected wrong per element of B\A (averaged over chain)
  double iterate() {
    rethin();
    for (int i = 0; i < R_; ++i) {
      bool alldone = true;
      for (int s = covlo[i]; s <= covhi[i]; ++s) alldone &= (bool)vdone[s];
      if (alldone && cdone[i]) continue;
      double tphi = 0;
      for (int s = covlo[i]; s <= covhi[i]; ++s) tphi += phis[s];
      for (int x = 0; x < 2; ++x)
        for (int m = 0; m < Nb; ++m) {
          int cnt = Drow[i].sample(Rn);
          if (cnt > (int)a0.size()) { a0.resize(cnt); a1.resize(cnt); }
          int S = 0;
          for (int j = 0; j < cnt; ++j) {
            double u = Rn.uni() * tphi;
            int s = covlo[i];
            while (s < covhi[i] && u >= phis[s]) { u -= phis[s]; ++s; }
            int t = Rn.uni() < w1s[s];
            const vector<int> &sl = soft[t][s];
            size_t idx = sl[Rn.below(sl.size())];
            a0[j] = V[t][s].p0[idx]; a1[j] = V[t][s].p1[idx];
            S += Rn.uni() < a1[j];
          }
          C[x][i][m] = CE.msg(x, S, a0.data(), a1.data(), cnt);
        }
      if (alldone) cdone[i] = 1;
    }
    double tot = 0;
    for (int s = 0; s < Vb; ++s) {
      if (vdone[s]) { bool cd = true; for (int j = 0; j < w; ++j) cd &= (bool)cdone[s + j]; if (cd) continue; }
      double e[2] = {0, 0};
      for (int x = 0; x < 2; ++x)
        for (int m = 0; m < Nb; ++m) {
          int D = Dedge.sample(Rn);
          double L = L0;
          for (int j = 0; j < D - 1; ++j) L += C[x][s + (int)Rn.below(w)][Rn.below(Nb)];
          L = L > PR.clip ? PR.clip : (L < -PR.clip ? -PR.clip : L);
          V[x][s].set(m, L);
          e[x] += x ? V[x][s].p0[m] : V[x][s].p1[m];
        }
      berr[s] = (e[1] + (PR.nd - 1) * e[0]) / Nb;
      if (berr[s] < 1e-12) vdone[s] = 1;
    }
    for (int s = 0; s < Vb; ++s) tot += berr[s];
    return tot / Vb;
  }
  int iters_done = 0;
  double err = 1;
  // front tracking: fraction of variable blocks with berr < 1e-3
  bool run(vector<pair<int, double>> *trace) {
    double best = 1e300;
    int bestit = 0;
    for (int it = 1; it <= PR.iters; ++it) {
      err = iterate();
      iters_done = it;
      int nd_ = 0;
      for (int s = 0; s < Vb; ++s) nd_ += berr[s] < 1e-3;
      if (trace) trace->push_back({it, (double)nd_ / Vb});
      if (PR.verbose && it % 10 == 0) fprintf(stderr, "it %d err %.3e decoded_blocks %d/%d\n", it, err, nd_, Vb);
      if (err < PR.target) return true;
      // progress measure: number of decoded blocks or error decrease
      double prog = err * (1.0 + Vb - nd_);
      if (prog < 0.99 * best) { best = prog; bestit = it; }
      if (it - bestit > PR.stall) return false;
    }
    return false;
  }
};

static void parse(int argc, char **argv) {
  int k = 4;
  for (int i = 1; i < argc; ++i) {
    string a = argv[i];
    size_t eq = a.find('=');
    if (eq == string::npos) continue;
    string key = a.substr(0, eq), v = a.substr(eq + 1);
    if (key == "q") PR.q = atoi(v.c_str());
    else if (key == "k") k = atoi(v.c_str());
    else if (key == "nd") PR.nd = atof(v.c_str());
    else if (key == "r") PR.r = atof(v.c_str());
    else if (key == "N") PR.N = atoi(v.c_str());
    else if (key == "iters") PR.iters = atoi(v.c_str());
    else if (key == "stall") PR.stall = atoi(v.c_str());
    else if (key == "verbose") PR.verbose = atoi(v.c_str());
    else if (key == "rdeg") PR.rdeg = atoi(v.c_str());
    else if (key == "seed") PR.seed = strtoull(v.c_str(), 0, 10);
    else if (key == "lo") PR.lo = atof(v.c_str());
    else if (key == "hi") PR.hi = atof(v.c_str());
    else if (key == "tol") PR.tol = atof(v.c_str());
    else if (key == "clip") PR.clip = atof(v.c_str());
    else if (key == "target") PR.target = atof(v.c_str());
    else if (key == "w") PR.w = atoi(v.c_str());
    else if (key == "wfrac") PR.wfrac = atof(v.c_str());
    else if (key == "Nb") PR.Nb = atoi(v.c_str());
    else if (key == "noise") PR.noise = atof(v.c_str());
    else if (key == "genie") PR.genie = atoi(v.c_str());
    else if (key == "mode") PR.mode = v;
    else if (key == "kdist") {
      size_t pos = 0;
      while (pos < v.size()) {
        size_t c = v.find(',', pos);
        string item = v.substr(pos, c == string::npos ? string::npos : c - pos);
        size_t col = item.find(':');
        PR.deg.push_back(atoi(item.substr(0, col).c_str()));
        PR.fnode.push_back(atof(item.substr(col + 1).c_str()));
        if (c == string::npos) break;
        pos = c + 1;
      }
    }
  }
  if (PR.deg.empty()) { PR.deg = {k}; PR.fnode = {1.0}; }
  // sort by degree, normalise
  vector<pair<int, double>> z;
  double s = 0;
  for (size_t i = 0; i < PR.deg.size(); ++i) { z.push_back({PR.deg[i], PR.fnode[i]}); s += PR.fnode[i]; }
  sort(z.begin(), z.end());
  for (size_t i = 0; i < z.size(); ++i) { PR.deg[i] = z[i].first; PR.fnode[i] = z[i].second / s; }
}
static string kdesc() {
  string o;
  char b[64];
  for (size_t i = 0; i < PR.deg.size(); ++i) { snprintf(b, 64, "%s%d:%.4f", i ? "," : "", PR.deg[i], PR.fnode[i]); o += b; }
  return o;
}
static double LBd() { double p = 1 / PR.nd; return PR.nd * (-(p * log2(p) + (1 - p) * log2(1 - p))); }

int main(int argc, char **argv) {
  parse(argc, argv);
  double lq = PR.q ? log2((double)PR.q) : NAN;
  if (PR.mode == "run" || PR.mode == "bethe") {
    Uniform U;
    U.init(PR.r, PR.seed);
    bool ok = U.run();
    double hb = NAN;
    if (PR.mode == "bethe") hb = U.bethe(4 * PR.N);
    double miss, fp;
    U.hard_errors(PR.N, miss, fp);
    printf("{\"mode\":\"%s\",\"q\":%d,\"kdist\":\"%s\",\"kbar\":%.4f,\"nd\":%g,\"r\":%.4f,\"noise\":%g,\"N\":%d,\"ok\":%d,\"iters\":%d,\"err\":%.4e,\"miss\":%.5f,\"fp\":%.5f,\"bethe_HXgY_bits_per_d\":%.5f}\n",
           PR.mode.c_str(), PR.q, kdesc().c_str(), kbar(), PR.nd, PR.r, PR.noise, PR.N, ok, U.iters_done, U.err, miss, fp, hb);
    return 0;
  }
  if (PR.mode == "unit") {  // brute-force check of the check-node message for small degree
    Rng G{7};
    CheckEval CE; CE.q = PR.q; CE.clip = 1e9;
    double maxd = 0;
    for (int t = 0; t < 2000; ++t) {
      int cnt = 1 + (int)G.below(10), T = (int)G.below(cnt + 1), x = (int)G.below(2);
      vector<double> a0(cnt), a1(cnt);
      for (int j = 0; j < cnt; ++j) { a1[j] = G.uni(); a0[j] = 1 - a1[j]; }
      int y = x + T;
      double P[2] = {0, 0};
      for (int m = 0; m < (1 << cnt); ++m) {
        double pr = 1; int s = 0;
        for (int j = 0; j < cnt; ++j) { if (m >> j & 1) { pr *= a1[j]; s++; } else pr *= a0[j]; }
        for (int xt = 0; xt < 2; ++xt) { int tot = s + xt; bool okk = PR.q ? (tot % PR.q == y % PR.q) : tot == y; if (okk) P[xt] += pr; }
      }
      double ref = log(P[0] / P[1]), got = CE.msg(x, T, a0.data(), a1.data(), cnt);
      if (P[1] == 0 || P[0] == 0) continue;  // infinite LLR: code returns +-clip (checked separately)
      double dd = fabs(ref - got) / (1 + fabs(ref)); if (dd > 1e-6 && t < 100000) fprintf(stderr, "cnt %d T %d x %d ref %g got %g\n", cnt, T, x, ref, got); maxd = max(maxd, dd);
    }
    printf("unit q=%d max rel diff %.3e\n", PR.q, maxd);
    return 0;
  }
  if (PR.mode == "thr") {
    double lo = PR.lo, hi = PR.hi;
    int itlo = 0, ithi = 0;
    while (hi - lo > PR.tol) {
      double m = 0.5 * (lo + hi);
      Uniform U;
      U.init(m, PR.seed);
      bool ok = U.run();
      if (PR.verbose) fprintf(stderr, "r=%.4f ok=%d iters=%d err=%.3e\n", m, ok, U.iters_done, U.err);
      if (ok) { hi = m; ithi = U.iters_done; } else { lo = m; itlo = U.iters_done; }
    }
    printf("{\"mode\":\"thr\",\"q\":%d,\"kdist\":\"%s\",\"kbar\":%.4f,\"nd\":%g,\"N\":%d,\"iters_max\":%d,\"seed\":%llu,\"r_lo\":%.4f,\"r_hi\":%.4f,\"iters_at_hi\":%d,\"iters_at_lo\":%d,\"raw_cost_over_LB\":%.4f}\n",
           PR.q, kdesc().c_str(), kbar(), PR.nd, PR.N, PR.iters, (unsigned long long)PR.seed, lo, hi, ithi, itlo, hi * lq / LBd());
    return 0;
  }
  if (PR.mode == "bsc") {  // bisect nd: success for small p (large nd); report p*
    double plo = PR.lo, phi = PR.hi;  // p range
    while (phi - plo > PR.tol) {
      double m = 0.5 * (plo + phi);
      PR.nd = 1 / m;
      Uniform U;
      U.init(1.0, PR.seed);
      bool ok = U.run();
      if (PR.verbose) fprintf(stderr, "p=%.5f ok=%d iters=%d\n", m, ok, U.iters_done);
      if (ok) plo = m; else phi = m;
    }
    printf("{\"mode\":\"bsc\",\"kdist\":\"%s\",\"rdeg\":%d,\"q\":%d,\"N\":%d,\"p_lo\":%.5f,\"p_hi\":%.5f}\n", kdesc().c_str(), PR.rdeg, PR.q, PR.N, plo, phi);
    return 0;
  }
  if (PR.mode == "opt") {
    // hill-climb on node-degree fractions over the support PR.deg (initial fractions PR.fnode),
    // objective at fixed r: converged -> -10 + iters/T, else log10(final err). Common random
    // numbers (same seed) for every candidate at a given r. r is lowered by 1% whenever the
    // incumbent converges in < 60% of the iteration budget. Stability: lambda_2 * rho'(1) * B < 1.
    int K = (int)PR.deg.size();
    vector<double> f = PR.fnode;
    double r = PR.r;
    double p = 1 / PR.nd, Bh = 2 * sqrt(p * (1 - p));
    auto stable = [&](const vector<double> &g, double rr) {
      double f2 = 0;
      for (int i = 0; i < K; ++i) if (PR.deg[i] == 2) f2 = g[i];
      // lambda_2 = 2 f2 / kbar ; rho'(1) = kbar * nd / r  =>  2 f2 nd Bh / r < 1   (q = 2 only)
      return PR.q != 2 || 2 * f2 * PR.nd * Bh / rr < 0.97;
    };
    auto score = [&](const vector<double> &g, double rr, u64 sd) {
      PR.fnode = g;
      Uniform U;
      U.init(rr, sd);
      bool ok = U.run();
      return ok ? -10.0 + (double)U.iters_done / PR.iters : log10(max(U.err, 1e-12));
    };
    Rng G{PR.seed * 31 + 5};
    u64 sd = PR.seed;
    double cur = score(f, r, sd);
    int evals = 1;
    int maxev = PR.stall * 0 + atoi(getenv("OPT_EVALS") ? getenv("OPT_EVALS") : "400");
    while (evals < maxev) {
      if (cur < -10 + 0.6) {
        r *= 0.99;
        sd++;
        cur = score(f, r, sd); evals++;
        fprintf(stderr, "lower r -> %.4f  score %.3f  f=", r, cur);
        for (int i = 0; i < K; ++i) fprintf(stderr, "%d:%.3f ", PR.deg[i], f[i]);
        fprintf(stderr, "\n");
        continue;
      }
      vector<double> g = f;
      int i = (int)G.below(K), j = (int)G.below(K);
      if (i == j) continue;
      double dl = (0.005 + 0.06 * G.uni()) * (g[i] > 0 ? 1 : 0);
      dl = min(dl, g[i]);
      if (dl <= 0) continue;
      g[i] -= dl; g[j] += dl;
      if (!stable(g, r)) continue;
      double sc = score(g, r, sd); evals++;
      if (sc < cur) {
        f = g; cur = sc;
        fprintf(stderr, "  accept r=%.4f score %.3f  f=", r, cur);
        for (int t = 0; t < K; ++t) fprintf(stderr, "%d:%.3f ", PR.deg[t], f[t]);
        fprintf(stderr, "\n");
      }
    }
    PR.fnode = f;
    printf("{\"mode\":\"opt\",\"q\":%d,\"nd\":%g,\"r_final\":%.4f,\"score\":%.3f,\"kdist\":\"%s\",\"kbar\":%.4f,\"evals\":%d}\n",
           PR.q, PR.nd, r, cur, kdesc().c_str(), kbar(), evals);
    return 0;
  }
  if (PR.mode == "sc" || PR.mode == "scthr") {
    auto one = [&](double r, vector<pair<int, double>> *tr, int &its) {
      Coupled S;
      S.init(r, PR.seed);
      bool ok = S.run(tr);
      its = S.iters_done;
      if (PR.verbose) fprintf(stderr, "sc r=%.4f ok=%d iters=%d err=%.3e\n", r, ok, its, S.err);
      return ok;
    };
    if (PR.mode == "sc") {
      vector<pair<int, double>> tr;
      int its;
      bool ok = one(PR.r, &tr, its);
      printf("{\"mode\":\"sc\",\"q\":%d,\"kdist\":\"%s\",\"nd\":%g,\"r\":%.4f,\"w\":%d,\"wfrac\":%.4f,\"Nb\":%d,\"ok\":%d,\"iters\":%d,\"trace\":[",
             PR.q, kdesc().c_str(), PR.nd, PR.r, PR.w, PR.wfrac, PR.Nb, ok, its);
      for (size_t i = 0; i < tr.size(); ++i) if (i % 5 == 4 || i + 1 == tr.size()) printf("%s[%d,%.4f]", i > 4 ? "," : "", tr[i].first, tr[i].second);
      printf("]}\n");
      return 0;
    }
    double lo = PR.lo, hi = PR.hi;
    int ithi = 0;
    while (hi - lo > PR.tol) {
      double m = 0.5 * (lo + hi);
      int its;
      if (one(m, nullptr, its)) { hi = m; ithi = its; } else lo = m;
    }
    printf("{\"mode\":\"scthr\",\"q\":%d,\"kdist\":\"%s\",\"nd\":%g,\"w\":%d,\"wfrac\":%.4f,\"Nb\":%d,\"iters_max\":%d,\"r_lo\":%.4f,\"r_hi\":%.4f,\"iters_at_hi\":%d,\"raw_cost_over_LB\":%.4f}\n",
           PR.q, kdesc().c_str(), PR.nd, PR.w, PR.wfrac, PR.Nb, PR.iters, lo, hi, ithi, hi * lq / LBd());
    return 0;
  }
  fprintf(stderr, "unknown mode\n");
  return 1;
}
