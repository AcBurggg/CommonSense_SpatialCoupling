#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iterator>
#include <map>
#include <string>
#include <thread>
#include <unordered_map>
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
#ifdef _OPENMP
#include <omp.h>
#endif
static vector<u64> g_keys;   // keys=<file>: common ids, then Alice's, then Bob's
static int g_omp = 1;   // threads inside one BP run (option omp); set per parallel region, because
                         // omp_set_num_threads would only reach the main thread, not the trial threads
struct Rng {
  u64 s;
  u64 next() { return s = mix64(s); }
  u64 below(u64 n) { return (u64)(((__uint128_t)next() * n) >> 64); }
  double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};
typedef vector<pair<int, double>> KDist;
static double lchoose(double n, double k) {
  if (k <= 0 || k >= n) return 0;
  return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
}
static double h2(double p) {
  if (p <= 0 || p >= 1) return 0;
  return -(p * log2(p) + (1 - p) * log2(1 - p));
}
static inline int gray(int x) { return x ^ (x >> 1); }
static inline int ungray(int g) { return g ^ (g >> 1); }

struct Params {
  long n = 100000, a = 1000, b = 1000;
  double c = 12;        // fingerprint universe M = c * |A|
  double eta0 = 1.25;   // msg-1 rows per bit of model entropy
  double eta2 = 1.19;   // msg-2 rows per bit of log2 C(candidates, a')
  KDist kd0, kd2;
  string kd0s, kd2s;
  int iters = 500, giveup = 60, trials = 8, threads = 3, verbose = 0, stage = 9;
  double topup = 0.03, topup_grow = 1.0;
  int cold_retry = 1;   // after a top-up: if the warm continuation fails, restart BP from the priors
  // elimination finish for small leftovers of message 1 (ported from ../../../oneway/irr/osim.cpp)
  int ge = 1, ge_maxu = 6000, ge_sets = 16, ge_o2 = 1200, ge_o3 = 128, ge_kw = 3;
  int ge_lev = 9000;   // (c2f.cpp) largest set of uncertain bits the elimination of a level takes
  int ge_s2 = 0;   // (rows hold ~300 variables here: a second level of structural candidates is far too many)
  long ge_maxunsat = 400;
  int topup_max = 3;
  double eps_min = 2e-5, est = 1.0;
  // Estimated difference sizes. Alice sizes message 1 from a_hat = a * est * est_a * exp(est_sigma * N(0,1))
  // (same for b, independent noise), times (1 + margin). Bob does not need her estimates: he knows a - b =
  // |A| - |B| exactly once message 1 arrives, and the weight of the syndrome gives him a + b (reest = 1).
  double est_a = 1.0, est_b = 1.0, est_sigma = 0.0, margin = 0.0;
  int reest = 1;
  double eta_top = 0;   // a failed first decode asks for rows up to eta_top * (entropy at Bob's re-estimate); 0 = eta0
  // ... plus top_slope * (shortfall - top_dead), shortfall = (rows needed) / (rows received) - 1: a sketch that
  // was built for too few differences has rows that are too dense for the true sizes, and the rows added
  // later inherit that density, so the catch-up has to be more than proportional (batch e11)
  double top_slope = 1.0, top_dead = 0.05;
  // BP damping: new variable-to-check message = damp * old + (1 - damp) * new (0 = off, plain flooding).
  // With rows that hold thousands of variables (sparse differences) undamped flooding BP oscillates: in one
  // iteration hundreds of unflipped variables switch on together, in the next all of them switch off again,
  // and the run never starts although the code has room to spare (batch eth3, trace in eth_tr.sh).
  double damp = 0;
  int omp = 1;   // threads inside one BP run (large instances; the arithmetic and its order are unchanged)
  // Real keys: keys=<part file of eth_split> replaces the random elements (and n, a, b) by the ids in the file.
  // est_a_abs / est_b_abs: Alice's estimates of a and b as absolute numbers (e.g. total / number of parts:
  // she does not know the sizes of one part); 0 = use est, est_a, est_b as before.
  string keys;
  double est_a_abs = 0, est_b_abs = 0;
  int fin_depth = 4, fin_maxu = 60, resid_max = 200;
  int qbits = 12;       // (unused in this version)
  int extend = 2;       // 0 off, 1 add the second Gray bits and continue warm, 2 also restart cold if needed
  long fin_nodes = 2000000;
  double fin_llr = 10.0;
  u64 seed = 1;
  int skip = 0;
  double ftail = 1e-4;   // mismatch finder: sized for t pairs with P(more than t hidden pairs) < ftail
  int fextra = 0;        // ... plus this many
};

// ---------------------------------------------------------------------------------------------------
// columns: a function of (seed, item id) only, so both parties can compute them
static void gen_col(u64 seed, u64 id, long l, const KDist &kd, vector<int> &out) {
  Rng r{mix64(seed ^ mix64(id))};
  double u = r.uni(), acc = 0;
  int k = kd.back().first;
  for (auto &p : kd) {
    acc += p.second;
    if (u < acc) { k = p.first; break; }
  }
  if (k > l) k = (int)l;
  out.clear();
  for (int t = 0; t < k; ++t) {
    int row;
    bool dup;
    do {
      row = (int)r.below((u64)l);
      dup = false;
      for (int x : out) if (x == row) dup = true;
    } while (dup);
    out.push_back(row);
  }
}
// top-up block number blk of `add` rows: an item of base weight deg joins with probability deg*add/l0
static int gen_top(u64 seed, int blk, u64 id, int deg, long add, long l0) {
  Rng r{mix64(seed ^ mix64(id + 0x9e3779b97f4a7c15ULL * (u64)(blk + 1)) ^ 0x5851f42d4c957f2dULL)};
  if (r.uni() < min(1.0, (double)deg * (double)add / (double)l0)) return (int)r.below((u64)add);
  return -1;
}

struct Graph {
  long n = 0, l = 0, E = 0;
  vector<long> voff;
  vector<int> vrow;
  vector<long> coff;
  vector<int> cedge;
  void build_checks() {
    E = (long)vrow.size();
    coff.assign(l + 1, 0);
    for (long e = 0; e < E; ++e) coff[vrow[e] + 1]++;
    for (long i = 0; i < l; ++i) coff[i + 1] += coff[i];
    cedge.resize(E);
    vector<long> pos(coff.begin(), coff.end() - 1);
    for (long e = 0; e < E; ++e) cedge[pos[vrow[e]]++] = (int)e;
  }
};

// BP syndrome decoder with per-variable priors and (optionally) unreliable rows
struct Dec {
  u64 seed = 0;
  const KDist *kd = nullptr;
  long nv = 0, l0 = 0;
  vector<u64> vid;
  vector<float> prior;     // ln((1-p)/p)
  vector<long> blk;        // sizes of the top-up blocks
  Graph G;
  vector<unsigned char> deg0;
  vector<char> syn, hard, hs;
  vector<float> v2c, c2v, totv, tvf, xbuf;
  vector<int> evar;
  float cscale = 1.0f;     // 1 - 2*eps (row reliability)
  float damp = 0.f;        // see Params::damp
  long unsat = 0, fin_list = 0;
  int iters = 0;

  void item_rows(u64 id, vector<int> &out) const {
    gen_col(seed, id, l0, *kd, out);
    const int deg = (int)out.size();
    long off = l0;
    for (size_t t = 0; t < blk.size(); ++t) {
      int r = gen_top(seed, (int)t, id, deg, blk[t], l0);
      if (r >= 0) out.push_back((int)(off + r));
      off += blk[t];
    }
  }
  void build() {
    nv = (long)vid.size();
    G.n = nv; G.l = l0;
    G.voff.assign(nv + 1, 0);
    G.vrow.clear();
    G.vrow.reserve((size_t)nv * 8);
    deg0.resize(nv);
    vector<int> rows;
    for (long j = 0; j < nv; ++j) {
      gen_col(seed, vid[j], l0, *kd, rows);
      for (int r : rows) G.vrow.push_back(r);
      deg0[j] = (unsigned char)min<size_t>(255, rows.size());
      G.voff[j + 1] = (long)G.vrow.size();
    }
    G.build_checks();
    v2c.resize(G.E);
    c2v.assign(G.E, 0.f);
    for (long j = 0; j < nv; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) v2c[e] = prior[j];
    totv = prior;
    hard.assign(nv, 0);
    evar.clear();
  }
  void add_block(long add) {
    const long l_old = G.l;
    const int b = (int)blk.size();
    vector<long> nvoff(nv + 1, 0);
    vector<int> nvrow;
    vector<float> nv2c, nc2v;
    nvrow.reserve((size_t)G.E + (size_t)nv / 2);
    nv2c.reserve(nvrow.capacity());
    nc2v.reserve(nvrow.capacity());
    for (long j = 0; j < nv; ++j) {
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) {
        nvrow.push_back(G.vrow[e]);
        nv2c.push_back(v2c[e]);
        nc2v.push_back(c2v[e]);
      }
      int r = gen_top(seed, b, vid[j], deg0[j], add, l0);
      if (r >= 0) {
        nvrow.push_back((int)(l_old + r));
        nv2c.push_back(max(-35.f, min(35.f, totv[j])));
        nc2v.push_back(0.f);
      }
      nvoff[j + 1] = (long)nvrow.size();
    }
    G.voff.swap(nvoff);
    G.vrow.swap(nvrow);
    v2c.swap(nv2c);
    c2v.swap(nc2v);
    G.l = l_old + add;
    blk.push_back(add);
    G.build_checks();
    evar.clear();
  }
  // append variables (their columns over all blocks), keeping the messages of the existing ones
  void add_vars(const vector<u64> &ids, float pl0, const vector<float> *pls = nullptr) {
    vector<int> rows;
    for (size_t t = 0; t < ids.size(); ++t) {
      const u64 id = ids[t];
      const float pl = pls ? (*pls)[t] : pl0;
      item_rows(id, rows);
      int base = 0;
      for (int r : rows) base += (r < l0);
      vid.push_back(id);
      prior.push_back(pl);
      for (int r : rows) { G.vrow.push_back(r); v2c.push_back(pl); c2v.push_back(0.f); }
      G.voff.push_back((long)G.vrow.size());
      deg0.push_back((unsigned char)min(255, base));
      totv.push_back(pl);
      hard.push_back(0);
    }
    nv = (long)vid.size();
    G.n = nv;
    G.build_checks();
    evar.clear();
  }
  // ---- soft cardinality groups (c2f.cpp) -------------------------------------------------------------
  // Group g holds the memberships goff[g] .. goff[g+1]-1; membership m is variable gvar[m] with weight
  // exp(glw[m]) (the number of candidates of the group behind that variable). gpi[g][k] is the prior that
  // exactly k of the group's variables are 1 (k = 0..3). A group variable takes its prior from its groups:
  // prior[j] = sum of the group messages. The message of group g to member i is
  //   ln( sum_k pi_k E_k / sum_k pi_(k+1) E_k ),  E_k = elementary symmetric polynomial of degree k of the
  //   other members' odds w_j = exp(glw - (code LLR + messages of the other groups)).
  vector<long> goff;
  vector<int> gvar, gvidx, gv;
  vector<float> glw, gmsg, gsum;
  vector<array<float, 4>> gpi;
  vector<double> gcin, gnew;
  void group_pass(bool init) {
    const size_t ng = gpi.size();
    gcin.resize(gv.size());
    for (size_t t = 0; t < gv.size(); ++t) {
      double c = 0;
      if (!init) { const long j = gv[t]; for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) c += c2v[e]; }
      gcin[t] = c;
    }
    gnew.resize(gvar.size());
#pragma omp parallel num_threads(g_omp)
    {
      vector<double> w, pre, suf;
#pragma omp for schedule(static)
      for (long g = 0; g < (long)ng; ++g) {
        const long m0 = goff[g], m1 = goff[g + 1];
        const int m = (int)(m1 - m0);
        if (m == 0) continue;
        w.resize(m); pre.assign((size_t)(m + 1) * 4, 0.0); suf.assign((size_t)(m + 1) * 4, 0.0);
        for (int i = 0; i < m; ++i) {
          const int t = gvidx[m0 + i];
          double in = gcin[t] + (double)gsum[t] - (double)gmsg[m0 + i];
          if (in > 25) in = 25;
          if (in < -25) in = -25;
          w[i] = exp((double)glw[m0 + i] - in);
        }
        pre[0] = 1.0;
        for (int i = 0; i < m; ++i) {
          const double *p = &pre[(size_t)i * 4];
          double *q = &pre[(size_t)(i + 1) * 4];
          q[0] = p[0]; q[1] = p[1] + w[i] * p[0]; q[2] = p[2] + w[i] * p[1]; q[3] = p[3] + w[i] * p[2];
        }
        suf[(size_t)m * 4] = 1.0;
        for (int i = m - 1; i >= 0; --i) {
          const double *p = &suf[(size_t)(i + 1) * 4];
          double *q = &suf[(size_t)i * 4];
          q[0] = p[0]; q[1] = p[1] + w[i] * p[0]; q[2] = p[2] + w[i] * p[1]; q[3] = p[3] + w[i] * p[2];
        }
        const array<float, 4> &pi = gpi[g];
        for (int i = 0; i < m; ++i) {
          const double *p = &pre[(size_t)i * 4], *q = &suf[(size_t)(i + 1) * 4];
          const double E0 = 1.0, E1 = p[1] + q[1], E2 = p[2] + p[1] * q[1] + q[2], E3 = p[3] + p[2] * q[1] + p[1] * q[2] + q[3];
          const double num = pi[0] * E0 + pi[1] * E1 + pi[2] * E2 + pi[3] * E3;
          const double den = (pi[1] * E0 + pi[2] * E1 + pi[3] * E2) * exp((double)glw[m0 + i]);
          double msg = (den <= 0) ? 30.0 : (num <= 0 ? -30.0 : log(num / den));
          if (msg > 30) msg = 30;
          if (msg < -30) msg = -30;
          gnew[m0 + i] = msg;
        }
      }
    }
    for (size_t m = 0; m < gvar.size(); ++m)
      gmsg[m] = (!init && damp > 0) ? damp * gmsg[m] + (1.f - damp) * (float)gnew[m] : (float)gnew[m];
    std::fill(gsum.begin(), gsum.end(), 0.f);
    for (size_t m = 0; m < gvar.size(); ++m) gsum[gvidx[m]] += gmsg[m];
    for (size_t t = 0; t < gv.size(); ++t) prior[gv[t]] = max(-30.f, min(30.f, gsum[t]));
  }
  // call after vid / prior / goff / gvar / glw / gpi are filled and before build()
  void init_groups() {
    if (gpi.empty()) return;
    vector<int> pos(vid.size(), -1);
    gv.clear();
    gvidx.resize(gvar.size());
    for (size_t m = 0; m < gvar.size(); ++m) {
      if (pos[gvar[m]] < 0) { pos[gvar[m]] = (int)gv.size(); gv.push_back(gvar[m]); }
      gvidx[m] = pos[gvar[m]];
    }
    gmsg.assign(gvar.size(), 0.f);
    gsum.assign(gv.size(), 0.f);
    group_pass(true);
  }
  void reset() {
    if (!gpi.empty()) { std::fill(gmsg.begin(), gmsg.end(), 0.f); std::fill(gsum.begin(), gsum.end(), 0.f); group_pass(true); }
    for (long j = 0; j < nv; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) { v2c[e] = prior[j]; c2v[e] = 0.f; }
  }
  void run(int max_iters, int giveup) {
    const long E = G.E;
    tvf.resize(E);
    xbuf.resize(E);
    hs.assign(G.l, 0);
    long best = LONG_MAX;
    int best_it = 0;
    for (int it = 1; it <= max_iters; ++it) {
      {
        const float *pv = v2c.data();
        float *pt = tvf.data();
#pragma omp parallel for schedule(static) num_threads(g_omp)
        for (long e = 0; e < E; ++e) pt[e] = tanhf(0.5f * pv[e]);
      }
      {
        const float *pt = tvf.data();
        float *px = xbuf.data();
        const int *ce = G.cedge.data();
#pragma omp parallel for schedule(static) num_threads(g_omp)
        for (long i = 0; i < G.l; ++i) {
          const long a0 = G.coff[i], a1 = G.coff[i + 1];
          double prod = syn[i] ? -(double)cscale : (double)cscale;
          for (long a = a0; a < a1; ++a) {
            float t = pt[ce[a]];
            if (fabsf(t) < 1e-6f) t = (t < 0 ? -1e-6f : 1e-6f);
            px[a] = t;
            prod *= t;
          }
          for (long a = a0; a < a1; ++a) {
            float x = (float)(prod / px[a]);
            if (x > 0.999999f) x = 0.999999f;
            if (x < -0.999999f) x = -0.999999f;
            px[a] = x;
          }
        }
#pragma omp parallel for schedule(static) num_threads(g_omp)
        for (long a = 0; a < E; ++a) px[a] = logf((1.0f + px[a]) / (1.0f - px[a]));
        float *pc = c2v.data();
#pragma omp parallel for schedule(static) num_threads(g_omp)
        for (long a = 0; a < E; ++a) pc[ce[a]] = px[a];
      }
      if (!gpi.empty()) group_pass(false);
      std::fill(hs.begin(), hs.end(), 0);
#pragma omp parallel for schedule(static) num_threads(g_omp)
      for (long j = 0; j < nv; ++j) {
        float tot = prior[j];
        for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) tot += c2v[e];
        for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) {
          float v = tot - c2v[e];
          if (v > 35) v = 35;
          if (v < -35) v = -35;
          v2c[e] = damp > 0 ? damp * v2c[e] + (1.f - damp) * v : v;
        }
        hard[j] = tot < 0;
        totv[j] = tot;
      }
      for (long j = 0; j < nv; ++j)
        if (hard[j])
          for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) hs[G.vrow[e]] ^= 1;
      long u = 0;
      for (long i = 0; i < G.l; ++i) u += (hs[i] != syn[i]);
      unsat = u;
      ++iters;
      if (u == 0) break;
      if (u < best) { best = u; best_it = it; }
      if (giveup > 0 && it - best_it >= giveup) break;
    }
  }
  void flip(long v) {
    hard[v] ^= 1;
    for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) {
      const int r = G.vrow[e];
      hs[r] ^= 1;
      unsat += (hs[r] != syn[r]) ? 1 : -1;
    }
  }
  void need_evar() {
    if (!evar.empty()) return;
    evar.resize(G.E);
    for (long j = 0; j < nv; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) evar[e] = (int)j;
  }
  // Elimination finish: information-set decoding restricted to a candidate set U (the "BP+OSD" recipe with
  // random information sets). Everything outside U keeps its BP decision.
  //   U    = variables with |LLR| < T, plus the light columns (weight <= ge_kw) near the unsatisfied rows.
  //   GE   = Gaussian elimination of "every row satisfied" over U in some column order; the dependent
  //          ("free") columns keep their BP decision in the base solution.
  //   list = base solution, then the solutions with 1, 2 (and, with few free columns, 3) free columns
  //          flipped; the hash of Alice's Gray vector picks.
  //   The first order is "least reliable first"; further information sets use random column orders, because
  //   BP can be confidently wrong inside a trapping set. If nothing passes, T is raised.
  // The simulation computes how many free columns of the TRUE solution differ from the BP decision and
  // accepts when that number is within the list; fin_list records how many candidates the list holds.
  bool ge_finish(const vector<char> &truth, const Params &P, u64 rseed) {
    need_evar();
    const float Ts[] = {5, 8, 11, 14, 17, 20, 24};
    const long n = nv;
    vector<int> rid(G.l, -1);
    vector<char> inU(n, 0), rseen(G.l, 0);
    long tested = 0;
    Rng sr{rseed ^ 0x7f4a7c15ULL};
    for (float T : Ts) {
      vector<pair<float, int>> ord;
      for (long j = 0; j < n; ++j) if (fabsf(totv[j]) < T) { inU[j] = 1; ord.push_back({fabsf(totv[j]), (int)j}); }
      if (P.ge_kw > 0) {
        vector<int> frontier, touched;
        for (long i = 0; i < G.l; ++i) if (hs[i] != syn[i]) { frontier.push_back((int)i); rseen[i] = 1; touched.push_back((int)i); }
        const int levels = (unsat <= P.ge_s2) ? 2 : 1;
        for (int lev = 0; lev < levels; ++lev) {
          vector<int> next;
          for (int r : frontier)
            for (long a = G.coff[r]; a < G.coff[r + 1]; ++a) {
              const int v = evar[G.cedge[a]];
              if (G.voff[v + 1] - G.voff[v] > P.ge_kw) continue;
              if (!inU[v]) { inU[v] = 1; ord.push_back({fabsf(totv[v]), v}); }
              for (long e = G.voff[v]; e < G.voff[v + 1]; ++e)
                if (!rseen[G.vrow[e]]) { rseen[G.vrow[e]] = 1; touched.push_back(G.vrow[e]); next.push_back(G.vrow[e]); }
            }
          frontier.swap(next);
        }
        for (int r : touched) rseen[r] = 0;
      }
      const int nu = (int)ord.size();
      const bool toobig = (nu > P.ge_maxu);
      bool found = false, cover = true;
      if (nu > 0 && !toobig) {
        sort(ord.begin(), ord.end());
        vector<int> U(nu);
        for (int c = 0; c < nu; ++c) U[c] = ord[c].second;
        vector<int> rows;
        for (int v : U)
          for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) {
            const int r = G.vrow[e];
            if (rid[r] < 0) { rid[r] = (int)rows.size(); rows.push_back(r); }
          }
        for (long i = 0; i < G.l && cover; ++i) if (hs[i] != syn[i] && rid[i] < 0) cover = false;
        const int nr = (int)rows.size();
        long outside = 0;
        for (long j = 0; j < n; ++j) outside += (!inU[j] && hard[j] != truth[j]);
        const int W = (nu + 1 + 63) / 64;
        const u64 rb = (u64)1 << (nu & 63);
        vector<u64> A;
        for (int set = 0; cover && set < P.ge_sets && !found; ++set) {
          if (set > 0)   // random column order
            for (int c = nu - 1; c > 0; --c) swap(U[c], U[(int)sr.below((u64)c + 1)]);
          A.assign((size_t)nr * W, 0);
          for (int c = 0; c < nu; ++c)
            for (long e = G.voff[U[c]]; e < G.voff[U[c] + 1]; ++e) A[(size_t)rid[G.vrow[e]] * W + (c >> 6)] ^= (u64)1 << (c & 63);
          for (int i = 0; i < nr; ++i)
            if (hs[rows[i]] != syn[rows[i]]) A[(size_t)i * W + (nu >> 6)] |= rb;
          vector<char> isfree(nu, 1);
          int row = 0;
          for (int c = 0; c < nu && row < nr; ++c) {
            const int cw = c >> 6;
            const u64 cb = (u64)1 << (c & 63);
            int p = -1;
            for (int i = row; i < nr; ++i) if (A[(size_t)i * W + cw] & cb) { p = i; break; }
            if (p < 0) continue;
            if (p != row) for (int w = 0; w < W; ++w) swap(A[(size_t)p * W + w], A[(size_t)row * W + w]);
            const u64 *pr = &A[(size_t)row * W];
            for (int i = row + 1; i < nr; ++i)   // forward elimination is enough to find the free columns
              if (A[(size_t)i * W + cw] & cb) {
                u64 *q = &A[(size_t)i * W];
                for (int w = cw; w < W; ++w) q[w] ^= pr[w];
              }
            isfree[c] = 0;
            ++row;
          }
          bool consistent = true;
          for (int i = row; i < nr && consistent; ++i) if (A[(size_t)i * W + (nu >> 6)] & rb) consistent = false;
          if (!consistent) break;   // (does not depend on the column order)
          const long nfree = nu - row;
          const double f = (double)nfree;
          tested += 1 + nfree + (nfree <= P.ge_o2 ? (long)(f * (f - 1) / 2) : 0) + (nfree <= P.ge_o3 ? (long)(f * (f - 1) * (f - 2) / 6) : 0);
          if (outside != 0) break;  // (Bob would go through all sets; none can succeed)
          long order = 0;
          for (int c = 0; c < nu; ++c) if (isfree[c] && hard[U[c]] != truth[U[c]]) ++order;
          if (order <= 1 || (order == 2 && nfree <= P.ge_o2) || (order == 3 && nfree <= P.ge_o3)) {
            for (int c = 0; c < nu; ++c) {
              const int v = U[c];
              if (hard[v] != truth[v]) {
                hard[v] ^= 1;
                for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) hs[G.vrow[e]] ^= 1;
              }
            }
            unsat = 0;
            found = true;
          }
        }
        for (int r : rows) rid[r] = -1;
      }
      if (P.verbose >= 2) {
        long out2 = 0, wr = 0;
        for (long j = 0; j < n; ++j) if (hard[j] != truth[j]) { ++wr; if (!inU[j]) ++out2; }
        fprintf(stderr, "  ge T=%g: U %d cover %d unsat %ld wrong %ld (outside U %ld) -> %s\n", T, nu, (int)cover, unsat, wr, out2, found ? "solved" : (toobig ? "too big" : "no"));
      }
      for (auto &o : ord) inU[o.second] = 0;
      if (found) { fin_list = max(fin_list, tested); return true; }
      if (toobig) break;
    }
    return false;
  }
  // small flip sets (low-|LLR| variables) that satisfy EVERY row; the short hash picks among them
  bool finish(const vector<char> &truth, const Params &P) {
    need_evar();
    vector<int> U;
    for (long i = 0; i < G.l; ++i) if (hs[i] != syn[i]) U.push_back((int)i);
    vector<vector<int>> sols;
    vector<int> path;
    long nodes = 0;
    function<void(const vector<int> &, int)> dfs = [&](const vector<int> &cur, int depth) {
      if (cur.empty()) { auto s = path; sort(s.begin(), s.end()); sols.push_back(s); return; }
      if (depth >= P.fin_depth || nodes > P.fin_nodes) return;
      const int r = cur[0];
      for (long a = G.coff[r]; a < G.coff[r + 1]; ++a) {
        const int v = evar[G.cedge[a]];
        if (fabsf(totv[v]) > P.fin_llr) continue;
        if (find(path.begin(), path.end(), v) != path.end()) continue;
        if (++nodes > P.fin_nodes) return;
        vector<int> rows(G.vrow.begin() + G.voff[v], G.vrow.begin() + G.voff[v + 1]);
        sort(rows.begin(), rows.end());
        vector<int> nxt;
        set_symmetric_difference(cur.begin(), cur.end(), rows.begin(), rows.end(), back_inserter(nxt));
        if ((long)nxt.size() > (long)P.fin_maxu) continue;
        path.push_back(v);
        dfs(nxt, depth + 1);
        path.pop_back();
      }
    };
    dfs(U, 0);
    sort(sols.begin(), sols.end());
    sols.erase(unique(sols.begin(), sols.end()), sols.end());
    fin_list = max<long>(fin_list, (long)sols.size());
    long wrong0 = 0;
    for (long j = 0; j < nv; ++j) wrong0 += (hard[j] != truth[j]);
    for (auto &s : sols) {
      long wr = wrong0;
      for (int v : s) wr += (hard[v] != truth[v]) ? -1 : 1;
      if (wr == 0) {
        for (int v : s) flip(v);
        return true;
      }
    }
    return false;
  }
  bool cw_fix(const vector<char> &truth) {
    need_evar();
    auto colkey = [&](const vector<int> &rows) {
      u64 h = 0x243f6a8885a308d3ULL;
      for (int r : rows) h = mix64(h ^ (u64)(r + 1));
      return h;
    };
    auto sorted_col = [&](long j, vector<int> &out) {
      out.assign(G.vrow.begin() + G.voff[j], G.vrow.begin() + G.voff[j + 1]);
      sort(out.begin(), out.end());
    };
    unordered_multimap<u64, int> cmap;
    cmap.reserve((size_t)(nv * 1.3));
    vector<int> rv, ru, nx, rw;
    for (long j = 0; j < nv; ++j) { sorted_col(j, rv); if (!rv.empty()) cmap.emplace(colkey(rv), (int)j); }
    long wrong0 = 0;
    for (long j = 0; j < nv; ++j) wrong0 += (hard[j] != truth[j]);
    vector<vector<int>> sols;
    for (long v = 0; v < nv; ++v) {
      if (!hard[v]) continue;
      sorted_col(v, rv);
      if (rv.empty()) continue;
      const int r = rv[0];
      for (long a = G.coff[r]; a < G.coff[r + 1]; ++a) {
        const int u = evar[G.cedge[a]];
        if (u == (int)v) continue;
        sorted_col(u, ru);
        nx.clear();
        set_symmetric_difference(rv.begin(), rv.end(), ru.begin(), ru.end(), back_inserter(nx));
        if (nx.empty()) { sols.push_back({(int)v, u}); continue; }
        auto range = cmap.equal_range(colkey(nx));
        for (auto it = range.first; it != range.second; ++it) {
          const int w = it->second;
          if (w == (int)v || w == u) continue;
          sorted_col(w, rw);
          if (rw == nx) sols.push_back({(int)v, u, w});
        }
      }
    }
    fin_list = max<long>(fin_list, (long)sols.size());
    for (auto &sl : sols) {
      long wr = wrong0;
      for (int v : sl) wr += (hard[v] != truth[v]) ? -1 : 1;
      if (wr == 0) {
        for (int v : sl) flip(v);
        return true;
      }
    }
    return false;
  }
  // single flips whose whole column is unsatisfied (e.g. one of two identical columns); hash picks.
  // Returns the number of candidates seen (alternatives the hash has to tell apart).
  long repair_subset(const vector<char> &truth, const Params &P) {
    long cand = 0;
    for (long v = 0; v < nv; ++v) {
      if (fabsf(totv[v]) > P.fin_llr) continue;
      const long d = G.voff[v + 1] - G.voff[v];
      if (d < 2) continue;
      bool all = true;
      for (long e = G.voff[v]; e < G.voff[v + 1] && all; ++e) all = (hs[G.vrow[e]] != syn[G.vrow[e]]);
      if (!all) continue;
      ++cand;
      if (hard[v] != truth[v]) flip(v);
    }
    return cand;
  }
};
