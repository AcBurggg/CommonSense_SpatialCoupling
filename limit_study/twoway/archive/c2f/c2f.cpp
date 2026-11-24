#include <unordered_map>
// c2f.cpp -- "coarse to fine" (C2F): a 5-message two-way SetX protocol built from one-bit sketches of
// Gray-coded counts, like FP-DF (../../fpdf/fpdf.cpp), but the party that sends first REMOVES its unique
// elements before it sends the fine sketch. FP-DF pays for every unique element of Alice twice at the fine
// resolution (Bob decodes its fingerprint, then names it back to her). Here Bob only learns the COARSE cell
// of each of Alice's unique elements; the fine resolution is paid once per unique element.
//
//   msg 1  A->B  T1: every element is hashed to one of M1 = x1 * max(a, b) coarse cells (several elements
//                per cell). Alice sends H1 * Gray(count_A mod 4). Bob decodes the count difference per cell:
//                +1 ("up": Alice holds an element he lacks), -1 ("down"), 2 (two of one kind), 0.
//   msg 2  B->A  the up cells as a subset of the M1 cells (entropy coded, no sketch), and T2: a sketch of his
//                elements IN THE UP CELLS ONLY, keyed by (up cell, fine fingerprint). Alice decodes which of
//                her elements in each up cell he lacks: exactly one per cell (a cardinality factor in BP).
//   msg 3  A->B  flags (ties, unresolved cells), and T3: a sketch of all her elements EXCEPT the unique ones
//                she found, keyed by a third hash. For Bob the difference is now his own unique elements
//                (he knows their coarse cells: one per down cell, again a cardinality factor) plus the few
//                pairs that hide in one coarse cell. T4: a small sketch that settles those (MODELLED here).
//   msg 4  B->A  the leftovers: which of her remaining elements are unique (hidden pairs, ties); his hash.
//   msg 5  A->B  her hash (acknowledgement).
//
// Simulation conventions as in fpdf.cpp: common = n, |A| = n + a, |B| = n + b, LB = log2 C(|A|, a) +
// log2 C(|B|, b); a hash check is modelled by comparison with the truth (its bits are charged); entropy
// coders (subsets) are charged at their ideal length. The three sketches T1, T2, T3 are really decoded.
// T4 and the last designation are charged from a model and settled from the truth (see NOTES.md).
//
// Build: g++ -O3 -march=native -ffast-math -std=c++17 -fopenmp -o c2f c2f.cpp -lpthread
#include "core.h"

struct CP {
  double x1 = 20;      // coarse cells per max(a, b)
  double c2 = 16;      // T2: fine fingerprints per element of an up cell
  double c3 = 16;      // T3: cells per candidate element of Bob
  double c3n = 0;      // T3: if > 0, the table has c3n * |A| cells (the size of the FP-DF table) instead
  int bg3 = 0;         // fine = 3: 1 = all of Bob's elements are variables of message 3 (hidden pairs at their prior)
  int mf = 24;         // fine = 3: bits per symbol of the mismatch finder
  int grp3 = 0;        // fine = 3: 1 = one factor per coarse cell that expects missing elements
  double eta1 = 1.15, eta2 = 1.20, eta3 = 1.20, eta4 = 1.5;
  string kd1s, kd2s, kd3s;
  KDist kd1, kd2, kd3;
  int grp = 1;         // cardinality factors on (1) / off (0: independent priors, for the ablation)
  double pi2 = -1;     // T3: prior that a down group shows two flips (default 1/c3 + la*lb)
  int stage = 9;
  // fine = 1: the fine stages are level-coded hash sums (see level_resolve); fine = 0: Gray-count tables T2, T3
  int fine = 1;
  int T = 20;              // bits of the per-element hash (levels)
  double etaL = 1.06;      // rows per bit of expected entropy of a level
  double sigL = 3.0;       // ... plus sigL * sqrt(expected entropy) ...
  double lminL = 12;       // ... plus lminL rows
  string kdLs, kdSs = "4:0.5,6:0.5";
  KDist kdL, kdS;
  long lsmall = 600;       // levels with fewer rows use the mix kdS
};

struct TabRes {
  bool ok = false;
  long rows = 0, nv = 0, u0 = -1, w0 = -1, ext = 0, flips = 0;
  int tops = 0, iters = 0, ge = 0, cold = 0;
};
struct GroupSpec {
  vector<int> cells;
  vector<float> lw;
  array<float, 4> pi;
};

// Decode one Gray-count sketch at the receiver.
//   cS, cR   counts per cell of the sender and of the receiver (the sender's are the truth: they give the
//            syndrome and the emulated hash check)
//   pplus    receiver's prior that the sender holds ONE MORE element in the cell (0: no variable)
//   pminus   ... ONE FEWER (0: no variable, unless the cell is in a group)
//   groups   cardinality priors on sets of "minus" variables
// fl[z]: bit 0 = the "plus" bit of cell z is flipped, bit 1 = the "minus" bit. Exact iff ok.
static TabRes tab_decode(const Params &P, const char *name, u64 cseed, const KDist &kd, long l, const vector<uint16_t> &cS,
                         const vector<uint16_t> &cR, const vector<float> &pplus, const vector<float> &pminus,
                         const vector<GroupSpec> &groups, vector<unsigned char> &fl, u64 rseed) {
  TabRes T;
  const long M = (long)cR.size();
  Dec D;
  D.seed = cseed; D.kd = &kd; D.l0 = l; D.damp = (float)P.damp;
  vector<int> idp(M, -1), idm(M, -1);
  vector<char> ing(M, 0);
  for (auto &g : groups) for (int z : g.cells) ing[z] = 1;
  auto llr = [](double p) { p = min(0.45, max(1e-12, p)); return (float)log((1 - p) / p); };
  for (long z = 0; z < M; ++z) {
    const int o = cR[z], up = o & 1;
    if (pplus[z] > 0) { idp[z] = (int)D.vid.size(); D.vid.push_back((u64)(2 * z + up)); D.prior.push_back(llr(pplus[z])); }
    if (pminus[z] > 0 || (o > 0 && ing[z])) {   // (o = 0: the second Gray bit of an empty cell)
      idm[z] = (int)D.vid.size();
      D.vid.push_back((u64)(2 * z + 1 - up));
      D.prior.push_back(ing[z] ? 0.f : llr(pminus[z]));
    }
  }
  if (!groups.empty()) {
    for (auto &g : groups) {
      D.goff.push_back((long)D.gvar.size());
      for (size_t t = 0; t < g.cells.size(); ++t) {
        const int j = idm[g.cells[t]];
        if (j < 0) continue;
        D.gvar.push_back(j);
        D.glw.push_back(g.lw[t]);
      }
      D.gpi.push_back(g.pi);
    }
    D.goff.push_back((long)D.gvar.size());
    D.init_groups();
  }
  D.build();
  vector<char> truth(D.nv, 0);
  vector<u64> flips, dropped;
  for (long z = 0; z < M; ++z) {
    if (cS[z] == cR[z]) continue;
    const int diff = gray(cS[z] & 3) ^ gray(cR[z] & 3), up = cR[z] & 1;
    for (int bit = 0; bit < 2; ++bit)
      if ((diff >> bit) & 1) {
        const u64 id = (u64)(2 * z + bit);
        flips.push_back(id);
        const int j = (bit == up) ? idp[z] : idm[z];
        if (j >= 0) truth[j] = 1;
        else dropped.push_back(id);
      }
  }
  T.flips = (long)flips.size();
  auto set_syn = [&]() {
    D.syn.assign(D.G.l, 0);
    vector<int> rows;
    for (u64 id : flips) {
      D.item_rows(id, rows);
      for (int r : rows) D.syn[r] ^= 1;
    }
  };
  set_syn();
  D.cscale = (float)(1 - 2 * P.eps_min);
  unordered_set<u64> ext_set;
  auto wrong = [&]() { long w = 0; for (long j = 0; j < D.nv; ++j) w += (D.hard[j] != truth[j]); return w; };
  // a decoded flip whose partner bit is not a variable: add the partner (two events of one kind in a cell)
  auto extend_pass = [&]() -> bool {
    vector<u64> ids;
    for (long j = 0; j < D.nv; ++j)
      if (D.hard[j]) {
        const u64 other = D.vid[j] ^ 1ULL;
        const long z = (long)(D.vid[j] >> 1);
        const int up = cR[z] & 1;
        const int oj = ((int)(other & 1) == up) ? idp[z] : idm[z];
        if (oj < 0 && !ext_set.count(other)) ids.push_back(other);
      }
    if (ids.empty()) return false;
    for (u64 id : ids) ext_set.insert(id);
    D.add_vars(ids, llr(1e-3));
    for (u64 id : ids) {
      auto it = find(dropped.begin(), dropped.end(), id);
      truth.push_back(it != dropped.end());
      if (it != dropped.end()) dropped.erase(it);
    }
    T.ext += (long)ids.size();
    return true;
  };
  for (;;) {
    D.run(P.iters, P.giveup);
    if (T.u0 < 0) { T.u0 = D.unsat; T.w0 = wrong(); }
    if (P.extend) {
      for (int pass = 0; pass < 3 && D.unsat > 0; ++pass) {
        if (!extend_pass()) break;
        D.run(P.iters, P.giveup);
      }
      if (D.unsat > 0 && P.extend >= 2) {
        D.reset();
        D.run(P.iters, P.giveup);
        T.cold++;
        for (int pass = 0; pass < 3 && D.unsat > 0; ++pass) {
          if (!extend_pass()) break;
          D.run(P.iters, P.giveup);
        }
      }
    }
    if (D.unsat > 0 && D.unsat <= P.fin_maxu) D.finish(truth, P);
    if (D.unsat > 0) D.repair_subset(truth, P);
    if (D.unsat > 0 && P.ge && D.unsat <= P.ge_maxunsat && dropped.empty() && D.ge_finish(truth, P, rseed)) T.ge++;
    bool same = (D.unsat == 0) && dropped.empty();
    if (same) {
      bool eq = true;
      for (long j = 0; j < D.nv && eq; ++j) eq = (D.hard[j] == truth[j]);
      if (!eq) D.cw_fix(truth);
      for (long j = 0; j < D.nv && same; ++j) same = (D.hard[j] == truth[j]);
    }
    if (P.verbose >= 2)
      fprintf(stderr, "  %s attempt %d: cells %ld vars %ld rows %ld flips %ld | first BP unsat %ld wrong %ld | now unsat %ld wrong %ld dropped %zu ext %ld ge %d iters %d\n",
              name, T.tops, M, D.nv, D.G.l, T.flips, T.u0, T.w0, D.unsat, wrong(), dropped.size(), T.ext, T.ge, D.iters);
    if (same) { T.ok = true; break; }
    if (T.tops >= P.topup_max) break;
    const long add = max<long>(8, (long)ceil(P.topup * (double)l));
    D.add_block(add);
    set_syn();
    T.tops++;
  }
  fl.assign(M, 0);
  for (long j = 0; j < D.nv; ++j)
    if (D.hard[j]) {
      const long z = (long)(D.vid[j] >> 1);
      fl[z] |= ((int)(D.vid[j] & 1) == (cR[z] & 1)) ? 1 : 2;
    }
  T.rows = D.G.l; T.iters = D.iters; T.nv = D.nv;
  return T;
}

struct Result {
  bool ok = false, flagged = false, silent = false;
  int fail_stage = 0, msgs = 0, tops = 0;
  double b1 = 0, b2 = 0, b3 = 0, b4 = 0, b5 = 0, btop = 0;
  double bdes = 0, bflag = 0, bt4 = 0, bres = 0;
  long l1 = 0, l2 = 0, l3 = 0, M1 = 0, M2 = 0, M3 = 0;
  long nU1 = 0, nU2 = 0, nD1 = 0, ntie = 0, nunres = 0, res_s = 0, res_x = 0, wrong_assign = 0, wrong_rem = 0;
  TabRes t1, t2, t3;
  double H1 = 0, H2 = 0, H3 = 0, secs = 0, nh = 0;
  double E2 = 0, Hh2 = 0, rows2 = 0, E3 = 0, Hh3 = 0, rows3 = 0;   // level coding: model entropy, receiver's entropy, rows
  long nleft = 0, nhard = 0, raw2 = 0;
  double bits() const { return b1 + b2 + b3 + b4 + b5 + btop; }
};

static void dist4(double la, double lb, double pk[4]) {
  // P(u - w = k mod 4), u ~ Poisson(la), w ~ Poisson(lb)
  double pu[24], pw[24];
  pu[0] = exp(-la); pw[0] = exp(-lb);
  for (int i = 1; i < 24; ++i) { pu[i] = pu[i - 1] * la / i; pw[i] = pw[i - 1] * lb / i; }
  pk[0] = pk[1] = pk[2] = pk[3] = 0;
  for (int u = 0; u < 24; ++u)
    for (int w = 0; w < 24; ++w) pk[((u - w) % 4 + 4) % 4] += pu[u] * pw[w];
}
static double log2c(double n, double k) { return lchoose(n, k) / log(2.0); }

// ---------------------------------------------------------------------------------------------------
// Level-coded hash sums (fine = 1).
//
// Every element has a T-bit hash f(e). For a group (a coarse cell) the sender's and the receiver's XOR of
// f over their elements differ by delta = XOR of f over the elements only one of them holds. The receiver
// knows a short list of candidates for delta (the hashes of its own elements in the group, when exactly
// one of them is unique), so delta has about log2(list) bits of entropy although it is T bits long.
// The sender transmits the bit planes of its hash sums one level at a time, each as a sparse syndrome
// (one variable per group). At level t the receiver's prior for bit t follows from the candidates that
// agree with the bits decoded so far: for most groups the bit is known or a fair coin, so every level is
// close to an erasure channel, on which sparse codes with an elimination finish need few extra rows.
// BP on one sketch of all candidates cannot use "exactly one per group" at the start and needs about
// 1.3 x the entropy (fine = 0, batch t3); this construction pays the entropy level by level.

// plain syndrome decoding of N bits with priors llr = ln(P(0)/P(1))
static TabRes syn_decode(const Params &P, const char *name, u64 cseed, const KDist &kd, long l, const vector<float> &llr,
                         const vector<char> &truth, vector<char> &out, u64 rseed) {
  TabRes T;
  const long N = (long)llr.size();
  Dec D;
  D.seed = cseed; D.kd = &kd; D.l0 = l; D.damp = (float)P.damp;
  D.vid.resize(N);
  D.prior = llr;
  for (long j = 0; j < N; ++j) D.vid[j] = (u64)j;
  D.build();
  auto set_syn = [&]() {
    D.syn.assign(D.G.l, 0);
    vector<int> rows;
    for (long j = 0; j < N; ++j)
      if (truth[j]) {
        D.item_rows((u64)j, rows);
        for (int r : rows) D.syn[r] ^= 1;
      }
  };
  set_syn();
  D.cscale = (float)(1 - 2 * P.eps_min);
  auto wrong = [&]() { long w = 0; for (long j = 0; j < N; ++j) w += (D.hard[j] != truth[j]); return w; };
  // a level is close to an erasure channel: BP resolves what peels, the elimination does the rest, however
  // many rows are still unsatisfied (the uncertain bits are the ones with a small |LLR|)
  Params Q = P;
  Q.ge_maxu = P.ge_lev;
  for (;;) {
    D.run(P.iters, P.giveup);
    if (T.u0 < 0) { T.u0 = D.unsat; T.w0 = wrong(); }
    if (D.unsat > 0 && D.unsat <= P.fin_maxu) D.finish(truth, P);
    if (D.unsat > 0) D.repair_subset(truth, P);
    if (D.unsat > 0 && P.ge && D.ge_finish(truth, Q, rseed)) T.ge++;
    bool same = (D.unsat == 0);
    if (same) {
      if (wrong() != 0) D.cw_fix(truth);
      same = (wrong() == 0);
    }
    // every row satisfied but the level check fails (e.g. two uncertain bits with identical columns): the
    // elimination lists the solutions over the uncertain bits and the check picks
    if (!same && D.unsat == 0 && P.ge && D.ge_finish(truth, Q, rseed)) { T.ge++; same = (wrong() == 0); }
    if (P.verbose >= 3)
      fprintf(stderr, "    %s: vars %ld rows %ld | first BP unsat %ld wrong %ld | now unsat %ld wrong %ld ge %d iters %d\n", name, N, D.G.l, T.u0, T.w0, D.unsat, wrong(), T.ge, D.iters);
    if (same) { T.ok = true; break; }
    if (T.tops >= P.topup_max) break;
    D.add_block(max<long>(8, (long)ceil(P.topup * (double)l)));
    set_syn();
    T.tops++;
  }
  out.assign(N, 0);
  for (long j = 0; j < N; ++j) out[j] = D.hard[j];
  T.rows = D.G.l; T.iters = D.iters; T.nv = N;
  return T;
}

// expected entropy of bit t (0-based) of the hash of the one true candidate among m, given bits 0..t-1:
// K ~ Bin(m-1, 2^-t) other candidates agree with it so far, J ~ Bin(K, 1/2) of them have bit t set
static double lev_ent(int m, int t) {
  static thread_local vector<double> eK;
  if (eK.empty()) {
    eK.resize(200);
    for (int K = 0; K < 200; ++K) {
      double e = 0;
      for (int J = 0; J <= K; ++J) {
        const double pj = exp(lgamma(K + 1.0) - lgamma(J + 1.0) - lgamma(K - J + 1.0) - K * log(2.0));
        e += pj * 0.5 * (h2((J + 1.0) / (K + 1.0)) + h2((double)J / (K + 1.0)));
      }
      eK[K] = e;
    }
  }
  if (m <= 1) return 0;
  const int n = m - 1;
  const double q = pow(0.5, t);
  if (t == 0) return n < 200 ? eK[n] : 1.0 - 0.72 / (n + 1.0);
  double E = 0;
  for (int K = 0; K <= n && K < 200; ++K) {
    const double pK = exp(lgamma(n + 1.0) - lgamma(K + 1.0) - lgamma(n - K + 1.0) + K * log(q) + (n - K) * log1p(-q));
    E += pK * eK[K];
    if (pK < 1e-14 && K > n * q + 5) break;
  }
  return E;
}

struct LGroup {
  vector<uint32_t> cand;   // candidate values of delta that still agree with the decoded bits
  int m0 = 0;              // number of candidates at the start
  float pz = 0, eps = 0;   // prior mass of "delta = 0" and of "delta is none of the candidates" (uniform)
  uint32_t truth = 0;
  bool zero_ok = true;
};
struct LevRes {
  bool ok = true;
  double bits = 0, btop = 0, E = 0, H = 0, rows = 0;
  int tops = 0, raw = 0, ge = 0, iters = 0;
};

static LevRes level_resolve(const Params &P, const CP &C, const char *name, vector<LGroup> &G, int T, bool raw_ok, u64 cseed, u64 rseed, vector<uint32_t> &dec) {
  LevRes L;
  const long N = (long)G.size();
  dec.assign(N, 0);
  vector<float> llr(N);
  vector<char> truth(N), out;
  for (int t = 0; t < T; ++t) {
    const double g2 = pow(0.5, t);
    double E = 0, H = 0;
    for (long v = 0; v < N; ++v) {
      LGroup &g = G[v];
      const double mc = g.m0 > 0 ? (1.0 - g.pz - g.eps) / g.m0 : 0.0, mg = g.eps * g2, mz = g.zero_ok ? g.pz : 0.0;
      int n1 = 0;
      for (uint32_t c : g.cand) n1 += (c >> t) & 1;
      const double den = mz + mc * (double)g.cand.size() + mg, num = mc * n1 + mg / 2;
      double p = den > 0 ? num / den : 0.5;
      p = min(max(p, 1e-11), 1 - 1e-11);
      llr[v] = (float)log((1 - p) / p);
      H += h2(p);
      truth[v] = (char)((g.truth >> t) & 1);
      if (g.m0 > 0) E += (1 - g.eps) * lev_ent(g.m0, t) + g.eps;
      else E += h2(g.eps * g2 / 2) + g.eps * (1 - g2);
    }
    L.E += E; L.H += H;
    const long l = (long)ceil(C.etaL * E + C.sigL * sqrt(E) + C.lminL);
    if (raw_ok && l >= N) {   // an incompressible level: the bits themselves
      L.bits += (double)N; L.rows += (double)N; L.raw++;
      out.assign(truth.begin(), truth.end());
    } else {
      char nm[64];
      snprintf(nm, sizeof nm, "%s level %d", name, t);
      // short levels: no light columns (two uncertain bits must not share a column), the elimination does the work
      TabRes r = syn_decode(P, nm, cseed + 0x9e3779b97f4a7c15ULL * (u64)(t + 1), l < C.lsmall ? C.kdS : C.kdL, l, llr, truth, out, rseed + t);
      L.bits += (double)l + 16;
      L.btop += (double)(r.rows - l) + 32.0 * r.tops;
      L.rows += (double)r.rows;
      L.tops += r.tops; L.ge += r.ge; L.iters += r.iters;
      if (P.verbose >= 2)
        fprintf(stderr, "  %s level %d: groups %ld E %.0f H %.0f rows %ld (+%ld) | first BP unsat %ld wrong %ld | ge %d tops %d iters %d %s\n", name, t, N, E, H, l,
                r.rows - l, r.u0, r.w0, r.ge, r.tops, r.iters, r.ok ? "" : "FAILED");
      if (!r.ok) { L.ok = false; return L; }
    }
    for (long v = 0; v < N; ++v) {
      LGroup &g = G[v];
      const uint32_t bit = (uint32_t)out[v];
      if (bit) { g.zero_ok = false; dec[v] |= (1u << t); }
      size_t w = 0;
      for (size_t i = 0; i < g.cand.size(); ++i)
        if (((g.cand[i] >> t) & 1) == bit) g.cand[w++] = g.cand[i];
      g.cand.resize(w);
    }
  }
  return L;
}

// message 3 as a Gray-count table (T3), then messages 4 and 5. removedA: the elements Alice took out after
// message 2; dflag per designated cell: 0 resolved, 1 tie (all her elements of one fine cell removed),
// 2 unresolved up cell, 3 "2" cell in which she removed nothing.
static void stage3_gray(const Params &P, const CP &C, Result &R, long n, long a, long b, const vector<u64> &eid, const vector<int> &cell1,
                        const vector<uint16_t> &c1B, const vector<unsigned char> &fl1, const vector<int> &des, const vector<char> &dflag,
                        const vector<char> &removedA, double la, double lb, u64 h3s, u64 s3, u64 seed) {
  const long NB = n + b, NT = n + a + b, M1 = (long)c1B.size(), nd = (long)dflag.size();
  const double gB = (double)NB / (double)M1;
  auto inA = [&](long i) { return i < n + a; };
  auto inB = [&](long i) { return i < n || i >= n + a; };
  // ---------------- message 3 : A -> B, her elements without the unique ones she found ----------------
  R.bflag = log2c((double)nd, (double)R.ntie) + log2c((double)nd, (double)R.nunres) + (double)R.nU2 + 32;
  long n02 = 0;
  for (long j = R.nU1; j < nd; ++j) n02 += (dflag[j] == 3);
  const long M3 = C.c3n > 0 ? llround(C.c3n * (double)(n + a)) : max<long>(256, llround(C.c3 * max(1.0, (double)(R.nD1 + 2 * n02 + R.ntie)) * gB));
  R.M3 = M3;
  vector<int> cell3(NT);
  vector<uint16_t> c3S(M3, 0), c3R(M3, 0);
  for (long i = 0; i < NT; ++i) {
    cell3[i] = (int)(((__uint128_t)mix64(eid[i] ^ h3s) * (u64)M3) >> 64);
    if (inA(i) && !removedA[i]) c3S[cell3[i]]++;
    if (inB(i)) c3R[cell3[i]]++;
  }
  // Bob's groups: one per coarse cell in which he expects elements of his to be missing from her sketch
  vector<int> gid(M1, -1);
  vector<array<float, 4>> gpis;
  vector<int> gneed;
  const double p2 = C.pi2 >= 0 ? C.pi2 : min(0.3, 1.0 / C.c3 + la * lb);
  const double nh = (double)a * (double)b / (double)M1;   // expected number of pairs that share a coarse cell
  R.nh = nh;
  auto add_group = [&](long v, array<float, 4> pi, int need) { gid[v] = (int)gpis.size(); gpis.push_back(pi); gneed.push_back(need); };
  for (long v = 0; v < M1; ++v) {
    if (fl1[v] == 2) { add_group(v, {1e-6f, (float)(1 - p2 - p2 * p2 / 2), (float)p2, (float)(p2 * p2 / 2)}, 1); R.H3 += log2(max(1.0, (double)c1B[v])); }
    else if (des[v] >= 0) {
      const int f = dflag[des[v]];
      if (f == 3) { add_group(v, {1e-6f, 0.02f, (float)(1 - 0.02 - p2), (float)p2}, 2); R.H3 += log2c((double)c1B[v], 2.0); }
      else if (f == 1) { add_group(v, {1e-4f, (float)(1 - p2), (float)p2, 1e-6f}, 1); R.H3 += log2(max(1.0, (double)c1B[v])); }
      else if (f == 2) { add_group(v, {0.35f, 0.45f, 0.2f, 0.f}, 0); R.H3 += 1.5 + log2(max(1.0, (double)c1B[v])); }
    }
  }
  vector<GroupSpec> groups3(C.grp ? gpis.size() : 0);
  vector<vector<pair<int, int>>> gel(gpis.size());   // per group: (cell of T3, element) of Bob's candidates
  for (long i = 0; i < NT; ++i)
    if (inB(i) && gid[cell1[i]] >= 0) gel[gid[cell1[i]]].push_back({cell3[i], (int)i});
  vector<float> pp3(M3, (float)max(1e-9, (nh + 2.0 * R.nunres + 0.5) / (double)M3)), pm3(M3);
  const double eps_s = (nh + 0.5) / (double)NB;
  for (long z = 0; z < M3; ++z) pm3[z] = (float)min(0.3, eps_s * c3R[z]);
  for (size_t g = 0; g < gpis.size(); ++g) {
    sort(gel[g].begin(), gel[g].end());
    const double pe = (gneed[g] == 2 ? 2.0 : gneed[g] == 1 ? 1.0 : 0.7) / max(1.0, (double)gel[g].size());
    for (size_t t = 0; t < gel[g].size();) {
      size_t u = t;
      while (u < gel[g].size() && gel[g][u].first == gel[g][t].first) ++u;
      const int z = gel[g][t].first;
      if (C.grp) { groups3[g].cells.push_back(z); groups3[g].lw.push_back((float)log((double)(u - t))); pm3[z] = 0.f; }
      else pm3[z] = (float)min(0.45, pm3[z] + pe * (double)(u - t));
      t = u;
    }
    if (C.grp) groups3[g].pi = gpis[g];
  }
  R.H3 += nh * 2 * log2(2.718281828 * (double)M3 / max(1.0, nh));
  if (!C.grp) R.H3 += (double)R.nD1 * 1.4427;
  R.l3 = (long)ceil(C.eta3 * R.H3) + 16;
  vector<unsigned char> fl3;
  R.t3 = tab_decode(P, "T3", s3, C.kd3, R.l3, c3S, c3R, pp3, pm3, groups3, fl3, seed ^ 0x33);
  R.btop += (double)(R.t3.rows - R.l3) + 32.0 * R.t3.tops;
  R.tops += R.t3.tops;
  R.msgs += 1 + 2 * R.t3.tops;
  // T4 (modelled): sized by Alice for the expected number of hidden pairs, with a margin
  const double nhat = 1.25 * nh + 3 * sqrt(nh + 1) + 4;
  R.bt4 = C.c3n > 0 ? 0.0 : ceil(C.eta4 * nhat * (log2(64 * 2.718281828) + log2(max(2.0, (double)NB / (double)M3 + 1)))) + 64;
  R.b3 = R.bflag + (double)R.l3 + R.bt4 + 64 + 16;
  if (!R.t3.ok) { R.flagged = true; R.fail_stage = 3; return; }
  if (C.c3n > 0) {
    // ---------------- Bob settles his side from the flips alone ----------------
    // A "minus" flip is the fine cell of one element of his that her sketch lacks. With one element of his on
    // the cell that is the element. With several, he prefers the one whose coarse cell still expects a missing
    // element, then one whose coarse cell expects none; a tie is asked in message 4 and answered in message 5.
    vector<char> assigned(NT, 0);
    unordered_map<int, vector<int>> fc;
    long nplus = 0;
    for (long z = 0; z < M3; ++z) { if (fl3[z] & 2) fc[(int)z]; if (fl3[z] & 1) ++nplus; }
    for (long i = 0; i < NT; ++i)
      if (inB(i)) { auto it = fc.find(cell3[i]); if (it != fc.end()) it->second.push_back((int)i); }
    vector<int> got(gpis.size(), 0);
    for (auto &kv : fc)
      if (kv.second.size() == 1) { const int i = kv.second[0]; assigned[i] = 1; if (gid[cell1[i]] >= 0) got[gid[cell1[i]]]++; }
    long amb = 0, empty = 0;
    for (auto &kv : fc) {
      auto &v = kv.second;
      if (v.size() == 1) continue;
      if (v.empty()) { ++empty; continue; }
      int best = 9, nbest = 0, pick = -1;
      for (int i : v) {
        const int g = gid[cell1[i]];
        const int pr = g < 0 ? 2 : (got[g] < gneed[g] ? 1 : 3);
        if (pr < best) { best = pr; nbest = 1; pick = i; } else if (pr == best) ++nbest;
      }
      if (nbest == 1) { assigned[pick] = 1; if (gid[cell1[pick]] >= 0) got[gid[cell1[pick]]]++; }
      else ++amb;
    }
    long short_groups = 0;
    for (size_t g = 0; g < gpis.size(); ++g) short_groups += (got[g] < gneed[g]);
    for (long i = 0; i < NT; ++i) {
      const bool missing = inB(i) && !(inA(i) && !removedA[i]);
      if (assigned[i] && !missing) R.wrong_assign++;
      if (missing && !assigned[i]) R.res_s++;
      if (inA(i) && !inB(i) && !removedA[i]) R.res_x++;
      if (removedA[i] && i < n && dflag[des[cell1[i]]] != 1) R.wrong_rem++;
    }
    if (P.verbose >= 1)
      fprintf(stderr, "  T3 settle: minus cells %zu plus cells %ld | ambiguous %ld empty %ld groups short %ld | left: his %ld hers %ld wrong %ld\n",
              fc.size(), nplus, amb, empty, short_groups, R.res_s, R.res_x, R.wrong_assign);
    // message 4 : B -> A, the fine cells of her remaining unique elements (with 6 bits each to pick among her
    // elements of the cell), the cells he cannot settle, his hash; message 5 : A -> B, 8 bits per asked cell, her hash
    R.bres = log2c((double)M3, (double)nplus) + 6.0 * nplus + 8.0 * R.ntie + log2c((double)M3, (double)amb);
    R.b4 = R.bres + 64 + 16;
    R.b5 = 8.0 * amb + 64 + 16;
    R.msgs += 2;
    // what the simulation cannot settle is a failure: a wrong pick, or a missing element that no flip shows
    if (R.wrong_assign > 0 || R.wrong_rem > 0 || empty > 0 || R.res_s != amb || R.res_x != nplus) { R.flagged = true; R.fail_stage = 5; return; }
    R.ok = true;
    return;
  }

  // ---------------- Bob settles his side ----------------
  // Every "minus" flip of T3 is one element of his that her sketch lacks. A group that needs k elements and
  // has exactly k candidates on flipped cells is settled; what is left over goes to T4.
  vector<char> cap(M3, 0), assigned(NT, 0);
  for (long z = 0; z < M3; ++z) cap[z] = (fl3[z] == 2) ? 1 : 0;
  vector<char> gdone(gpis.size(), 0);
  for (bool changed = true; changed;) {
    changed = false;
    for (size_t g = 0; g < gpis.size(); ++g) {
      if (gdone[g] || gneed[g] == 0) continue;
      int cnt = 0;
      for (auto &pr : gel[g]) cnt += (cap[pr.first] > 0);
      if (cnt != gneed[g]) continue;
      bool distinct = true;   // two candidates of the group on one flipped cell cannot be told apart
      for (size_t t = 0; t + 1 < gel[g].size(); ++t)
        if (gel[g][t].first == gel[g][t + 1].first && cap[gel[g][t].first] > 0) distinct = false;
      if (!distinct) continue;
      for (auto &pr : gel[g]) if (cap[pr.first] > 0) { assigned[pr.second] = 1; cap[pr.first]--; }
      gdone[g] = 1;
      changed = true;
    }
  }
  for (long i = 0; i < NT; ++i) {
    const bool missing = inB(i) && !(inA(i) && !removedA[i]);   // an element of Bob's that her sketch lacks
    if (assigned[i] && !missing) R.wrong_assign++;
    if (missing && !assigned[i]) R.res_s++;
    if (inA(i) && !inB(i) && !removedA[i]) R.res_x++;
    if (removedA[i] && i < n && dflag[des[cell1[i]]] != 1) R.wrong_rem++;
  }
  if ((double)max(R.res_s, R.res_x) > nhat) {   // T4 was too small: a top-up
    R.tops++; R.msgs += 2;
    R.btop += ceil(C.eta4 * ((double)max(R.res_s, R.res_x) - nhat) * (log2(64 * 2.718281828) + log2(max(2.0, (double)NB / (double)M3 + 1)))) + 32;
  }
  // ---------------- message 4 : B -> A, the leftovers; message 5 : A -> B, acknowledgement ----------------
  R.bres = log2c((double)M3, (double)R.res_x) + 6.0 * R.res_x + 8.0 * R.ntie;
  R.b4 = R.bres + 64 + 16;
  R.b5 = 64 + 16;
  R.msgs += 2;
  if (R.wrong_assign > 0 || R.wrong_rem > 0) { R.flagged = true; R.fail_stage = 5; return; }
  R.ok = true;
}


// message 3 keyed by ELEMENT (fine = 3): a plain one-bit sketch of her set without the unique elements she
// found, as in the one-way protocol. Bob's variables are his elements in the coarse cells where he expects
// one to be missing (prior need/size; with bg3 = 1 also all his other elements at the prior of a hidden pair).
// What he cannot explain flips rows: her unique elements that are still in the sketch (hidden pairs, cells she
// could not resolve) and, without bg3, his own hidden unique elements. Those rows are treated as unreliable.
// Message 4 is the Reed-Solomon mismatch finder of FP-DF over the coarse cells (content hash of what each side
// presumes common): its error value at a located cell is the content hash of the element(s) that differ, so a
// cell with exactly one unique element of hers is settled by her at once. Other located cells are compared
// from scratch (message 5: a 16-bit hash of each of her elements there; message 6: his verdict).
// The finder is charged, not executed (fpdf.cpp executes the same finder).
static void stage3_elem(const Params &P, const CP &C, Result &R, long n, long a, long b, const vector<u64> &eid, const vector<int> &cell1,
                        const vector<uint16_t> &c1B, const vector<unsigned char> &fl1, const vector<int> &des, const vector<char> &dflag,
                        const vector<char> &removedA, u64 s3, u64 seed) {
  const long NB = n + b, NT = n + a + b, M1 = (long)c1B.size(), nd = (long)dflag.size();
  auto inA = [&](long i) { return i < n + a; };
  auto inB = [&](long i) { return i < n || i >= n + a; };
  R.bflag = log2c((double)nd, (double)R.ntie) + log2c((double)nd, (double)R.nunres) + (double)R.nU2 + 32;
  const double nh = (double)a * (double)b / (double)M1;   // expected number of pairs that share a coarse cell
  R.nh = nh;
  vector<signed char> need(M1, -1);
  for (long v = 0; v < M1; ++v) {
    if (fl1[v] == 2) need[v] = 1;
    else if (des[v] >= 0) {
      const int f = dflag[des[v]];
      if (f == 3) need[v] = 2; else if (f == 1) need[v] = 1; else if (f == 2) need[v] = 0;
    }
  }
  vector<int> var, vidx(NT, -1);
  vector<float> llr;
  vector<char> truth;
  double H = 0;
  const double pbg = (nh + 0.5) / (double)NB;
  for (long i = 0; i < NT; ++i) {
    if (!inB(i)) continue;
    const long v = cell1[i];
    double p;
    if (need[v] < 0) { if (!C.bg3) continue; p = pbg; }
    else p = min(0.5, (need[v] == 0 ? 0.5 : (double)need[v]) / max(1.0, (double)c1B[v]));
    vidx[i] = (int)var.size();
    var.push_back((int)i); llr.push_back((float)log((1 - p) / p));
    if (!(C.grp3 && need[v] >= 1)) H += h2(p);
    truth.push_back(!(inA(i) && !removedA[i]));
  }
  const long N = (long)var.size();
  if (C.grp3) for (long v = 0; v < M1; ++v) if (need[v] >= 1) H += log2c((double)max<int>(c1B[v], need[v]), (double)need[v]);
  // rows that Bob cannot explain
  vector<long> noise;
  for (long i = 0; i < NT; ++i) {
    if (inA(i) && !inB(i) && !removedA[i]) noise.push_back(i);                       // her unique elements still in the sketch
    else if (inB(i) && vidx[i] < 0 && !(inA(i) && !removedA[i])) noise.push_back(i); // his missing elements that are no variables
  }
  double kbar = 0;
  for (auto &kp : C.kd3) kbar += kp.first * kp.second;
  const double nq = (nh + (double)R.nunres) * (C.bg3 ? 1.0 : 2.0);   // what Bob expects
  double l = C.eta3 * H, q = 0;
  for (int t = 0; t < 4; ++t) { q = min(0.2, nq * kbar / max(1.0, l)); l = C.eta3 * H / max(0.2, 1 - h2(q)); }
  R.H3 = H; R.l3 = (long)ceil(l) + 16;
  Dec D;
  D.seed = s3; D.kd = &C.kd3; D.l0 = R.l3; D.damp = (float)P.damp;
  D.vid.resize(N);
  for (long j = 0; j < N; ++j) D.vid[j] = (u64)var[j];
  if (C.grp3) {   // "exactly need of his elements of this cell are missing" as a factor instead of independent priors
    vector<pair<int, int>> cv;
    for (long j = 0; j < N; ++j) { const long v = cell1[var[j]]; if (need[v] >= 1) cv.push_back({(int)v, (int)j}); }
    sort(cv.begin(), cv.end());
    for (size_t t = 0; t < cv.size();) {
      size_t u = t;
      while (u < cv.size() && cv[u].first == cv[t].first) ++u;
      D.goff.push_back((long)D.gvar.size());
      for (size_t w = t; w < u; ++w) { D.gvar.push_back(cv[w].second); D.glw.push_back(0.f); llr[cv[w].second] = 0.f; }
      if (need[cv[t].first] == 1) D.gpi.push_back({1e-5f, 0.985f, 0.0149f, 1e-4f});
      else D.gpi.push_back({1e-6f, 0.02f, 0.96f, 0.02f});
      t = u;
    }
    D.goff.push_back((long)D.gvar.size());
  }
  D.prior = llr;
  if (C.grp3) D.init_groups();
  D.build();
  auto set_syn = [&]() {
    D.syn.assign(D.G.l, 0);
    vector<int> rows;
    for (long j = 0; j < N; ++j) if (truth[j]) { D.item_rows((u64)var[j], rows); for (int r : rows) D.syn[r] ^= 1; }
    for (long i : noise) { D.item_rows((u64)i, rows); for (int r : rows) D.syn[r] ^= 1; }
  };
  set_syn();
  auto wrong = [&]() { long w = 0; for (long j = 0; j < N; ++j) w += (D.hard[j] != truth[j]); return w; };
  long u0 = -1, w0 = -1;
  int tops = 0;
  for (;;) {
    const double qq = min(0.2, nq * kbar / (double)D.G.l);
    D.cscale = (float)(1 - 2 * max(P.eps_min, qq));
    D.run(P.iters, P.giveup);
    if (u0 < 0) { u0 = D.unsat; w0 = wrong(); }
    const double expect = nq * kbar;
    if (P.verbose >= 1)
      fprintf(stderr, "  E3 attempt %d: vars %ld rows %ld (H %.0f, noise items %zu, q %.4f) | unsat %ld (expected about %.0f) wrong %ld iters %d\n",
              tops, N, (long)D.G.l, H, noise.size(), qq, (long)D.unsat, expect, wrong(), D.iters);
    if ((double)D.unsat <= 2.0 * expect + 30) break;         // converged as far as Bob can tell
    if (tops >= P.topup_max) break;
    D.add_block(max<long>(8, (long)ceil(P.topup * (double)R.l3)));
    set_syn();
    tops++;
  }
  R.t3.rows = D.G.l; R.t3.tops = tops; R.t3.u0 = u0; R.t3.w0 = w0; R.t3.iters = D.iters; R.t3.nv = N;
  R.btop += (double)(D.G.l - R.l3) + 32.0 * tops;
  R.tops += tops;
  R.msgs += 1 + 2 * tops;
  R.b3 = R.bflag + (double)R.l3 + 64 + 16;
  // ---------------- message 4 : the mismatch finder over the coarse cells ----------------
  // a cell is mismatched if the sets the two presume common differ there
  vector<int> cx(M1, 0), cw(M1, 0), cr(M1, 0);   // per coarse cell: her remaining unique elements, his wrong decisions, her wrong removals
  long nwrong = 0;
  for (long i = 0; i < NT; ++i) {
    if (inA(i) && !inB(i) && !removedA[i]) { cx[cell1[i]]++; R.res_x++; }
    if (inB(i)) {
      const bool missing = !(inA(i) && !removedA[i]);
      const bool decided = vidx[i] >= 0 && D.hard[vidx[i]];
      if (missing != decided) { cw[cell1[i]]++; ++nwrong; if (missing) R.res_s++; else R.wrong_assign++; }
    }
    if (removedA[i] && i < n && dflag[des[cell1[i]]] != 1) { R.wrong_rem++; cr[cell1[i]]++; }
  }
  long nmis = 0, npure = 0, scratch_bits = 0, nscratch = 0, nlisted = 0;
  vector<int> cA(M1, 0);
  for (long i = 0; i < NT; ++i) if (inA(i) && !removedA[i]) cA[cell1[i]]++;
  for (long v = 0; v < M1; ++v) {
    // an element of his that is missing in a cell where she was to remove only her own: he sees that she
    // removed a common element and lists the cell (unless the finder shows it anyway)
    if (cx[v] == 0 && cw[v] == 0) { if (cr[v] > 0) { ++nlisted; ++nscratch; scratch_bits += 17L * (cA[v] + cr[v]) + 17 + 24; } continue; }
    ++nmis;
    if (cx[v] == 1 && cw[v] == 0 && cr[v] == 0) ++npure;
    else { ++nscratch; scratch_bits += 17L * (cA[v] + cr[v]) + 17; }
  }
  const double mu = nh + (double)R.nunres + 1.0;
  int tf = (int)ceil(mu);
  { double pk = exp(-mu), cdf = pk; int k = 0; while (1 - cdf > P.ftail && k < 100000) { ++k; pk *= mu / k; cdf += pk; } tf = k + P.fextra; }
  const int mf = C.mf;
  double bfind = 2.0 * tf * mf;
  if (nmis > tf) { R.tops++; R.msgs += 2; R.btop += 2.0 * (nmis - tf) * mf + 32; }
  R.bres = bfind + 8.0 * R.ntie;
  R.b4 = R.bres + 64 + 16;
  R.b5 = 64 + 16 + (double)scratch_bits;
  R.msgs += 2 + (nscratch > 0 ? 1 : 0);
  if (nscratch > 0) R.b5 += 16;
  if (P.verbose >= 1)
    fprintf(stderr, "  E3 settle: wrong decisions %ld (missed %ld, false %ld) | her unique left %ld | mismatched cells %ld (finder sized for %d, %d-bit symbols): %ld settled by value, %ld from scratch (%ld bits), %ld of them listed by him (her wrong removals %ld)\n",
            nwrong, R.res_s, R.wrong_assign, R.res_x, nmis, tf, mf, npure, nscratch, scratch_bits, nlisted, R.wrong_rem);
  // not settled by this construction: far more mismatches than a decode that converged would leave
  if ((double)nmis > 4.0 * mu + 40) { R.flagged = true; R.fail_stage = 3; return; }
  R.ok = true;
}

// messages 2..5 with level-coded hash sums (message 1 and the designation are done by the caller)
static void fine_levels(const Params &P, const CP &C, Result &R, long n, long a, long b, const vector<u64> &eid, const vector<int> &cell1,
                        const vector<uint16_t> &c1B, const vector<unsigned char> &fl1, const vector<int> &des, const vector<int> &dcell,
                        double la, double lb, u64 hfs, u64 sL, u64 seed) {
  const long NB = n + b, NT = n + a + b, M1 = (long)c1B.size(), nd = (long)dcell.size();
  const int T = C.T;
  auto inA = [&](long i) { return i < n + a; };
  auto inB = [&](long i) { return i < n || i >= n + a; };
  auto f = [&](long i) { return (uint32_t)(mix64(eid[i] ^ hfs) >> (64 - T)); };
  const double q20 = la * la / (la * la + lb * lb + 1e-300), gB = (double)NB / (double)M1;
  vector<char> removedA(NT, 0), assigned(NT, 0);
  vector<char> dflag(nd, 0);   // 0: Alice removed her unique element(s) of the cell, 2 / 3: she did not (up cell / "2" cell)
  // ---------------- message 2 : the up cells, then his hash sums of those cells, level by level ----------------
  if (nd > 0) {
    vector<vector<int>> elA(nd);
    vector<LGroup> G2(nd);
    for (long i = 0; i < NT; ++i) {
      const int j = des[cell1[i]];
      if (j < 0) continue;
      const uint32_t h = f(i);
      if (inA(i)) { elA[j].push_back((int)i); G2[j].truth ^= h; }
      if (inB(i)) G2[j].truth ^= h;
    }
    for (long j = 0; j < nd; ++j) {
      LGroup &g = G2[j];
      if (j < R.nU1) {
        for (int i : elA[j]) g.cand.push_back(f(i));
        g.pz = 1e-9f; g.eps = (float)max(1e-4, la * lb);
      } else {
        if (elA[j].size() <= 80)
          for (size_t x = 0; x < elA[j].size(); ++x)
            for (size_t y = x + 1; y < elA[j].size(); ++y) g.cand.push_back(f(elA[j][x]) ^ f(elA[j][y]));
        g.pz = 0.f; g.eps = (float)max(1e-3, 1 - q20);
        if (g.cand.empty()) g.eps = 1.f;
      }
      g.m0 = (int)g.cand.size();
    }
    vector<uint32_t> dec2;
    LevRes L2 = level_resolve(P, C, "F2", G2, T, true, sL ^ 0x2222, seed ^ 0x22, dec2);
    R.E2 = L2.E; R.Hh2 = L2.H; R.rows2 = L2.rows; R.raw2 = L2.raw;
    R.l2 = (long)L2.bits;
    R.btop += L2.btop; R.tops += L2.tops; R.msgs += 2 * L2.tops;
    R.t2.ok = L2.ok; R.t2.tops = L2.tops; R.t2.ge = L2.ge; R.t2.iters = L2.iters;
    R.b2 = R.bdes + L2.bits + 64 + 16 + 20.0 * T;   // + hash of his sums, header, the row counts he asks for in message 3
    R.msgs += 1;
    if (!L2.ok) { R.flagged = true; R.fail_stage = 2; return; }
    for (long j = 0; j < nd; ++j) {
      const uint32_t d = dec2[j];
      if (j < R.nU1) {
        int hit = -1, cnt = 0;
        for (int i : elA[j]) if (f(i) == d) { hit = i; cnt++; }
        if (cnt == 1) removedA[hit] = 1;
        else { dflag[j] = 2; R.nunres++; }
      } else {
        int h1 = -1, h2 = -1, cnt = 0;
        if (elA[j].size() <= 80)
          for (size_t x = 0; x < elA[j].size(); ++x)
            for (size_t y = x + 1; y < elA[j].size(); ++y)
              if ((f(elA[j][x]) ^ f(elA[j][y])) == d) { h1 = elA[j][x]; h2 = elA[j][y]; cnt++; }
        if (cnt == 1) removedA[h1] = removedA[h2] = 1;
        else dflag[j] = 3;
      }
    }
  } else {
    R.b2 = R.bdes + 64 + 16 + 20.0 * T;
    R.msgs += 1;
  }
  if (C.stage <= 2) { R.ok = true; return; }
  if (C.fine == 3) {   // message 3 is a plain one-bit sketch keyed by element
    stage3_elem(P, C, R, n, a, b, eid, cell1, c1B, fl1, des, dflag, removedA, mix64(sL ^ 0x3333), seed);
    return;
  }
  if (C.fine == 2) {   // hybrid: message 3 is the Gray-count table T3
    stage3_gray(P, C, R, n, a, b, eid, cell1, c1B, fl1, des, dflag, removedA, la, lb, mix64(hfs ^ 0x3333), mix64(sL ^ 0x3333), seed);
    return;
  }
  // ---------------- message 3 : her hash sums of ALL cells, without the elements she removed ----------------
  long n3 = 0;
  for (long j = 0; j < nd; ++j) n3 += (dflag[j] != 0);
  R.bflag = log2c((double)nd, (double)n3) + 32;
  vector<LGroup> G3(M1);
  vector<vector<int>> elB(M1);
  for (long i = 0; i < NT; ++i) {
    const int v = cell1[i];
    const uint32_t h = f(i);
    if (inA(i) && !removedA[i]) G3[v].truth ^= h;
    if (inB(i)) {
      G3[v].truth ^= h;
      if (fl1[v] == 2 || (des[v] >= 0 && dflag[des[v]] == 3)) elB[v].push_back((int)i);
    }
  }
  const double eh = la * lb * 1.2 + 1e-9;   // a pair that hides in one coarse cell
  for (long v = 0; v < M1; ++v) {
    LGroup &g = G3[v];
    if (fl1[v] == 2) {
      for (int i : elB[v]) g.cand.push_back(f(i));
      g.pz = 1e-6f; g.eps = (float)max(1e-4, la * lb);
    } else if (des[v] >= 0) {
      const int fg = dflag[des[v]];
      if (fg == 0) { g.pz = (float)(1 - 2 * eh - 1e-4); g.eps = (float)(2 * eh + 1e-4); }
      else if (fg == 2) { g.pz = 0.f; g.eps = 1.f; }
      else {
        if (elB[v].size() <= 80)
          for (size_t x = 0; x < elB[v].size(); ++x)
            for (size_t y = x + 1; y < elB[v].size(); ++y) g.cand.push_back(f(elB[v][x]) ^ f(elB[v][y]));
        g.pz = 0.f; g.eps = g.cand.empty() ? 1.f : 0.2f;
      }
    } else { g.pz = (float)(1 - eh); g.eps = (float)eh; }
    g.m0 = (int)g.cand.size();
  }
  vector<uint32_t> dec3;
  LevRes L3 = level_resolve(P, C, "F3", G3, T, false, sL ^ 0x3333, seed ^ 0x33, dec3);
  R.E3 = L3.E; R.Hh3 = L3.H; R.rows3 = L3.rows;
  R.l3 = (long)L3.bits;
  R.btop += L3.btop; R.tops += L3.tops; R.msgs += 1 + 2 * L3.tops;
  R.t3.ok = L3.ok; R.t3.tops = L3.tops; R.t3.ge = L3.ge; R.t3.iters = L3.iters;
  // the cube sums (MODELLED): for a cell with one element on each side, f(x)^f(s) and f(x)^3 ^ f(s)^3 give both
  // hashes. Sent like the levels above; only the leftover cells are unknown, and Bob knows which they are.
  const double nh = (double)a * (double)b / (double)M1;
  R.nh = nh;
  const double nhat = 1.25 * nh + 3 * sqrt(nh + 1) + 4;
  R.bt4 = ceil(C.eta4 * nhat * T) + 64;
  R.b3 = R.bflag + L3.bits + R.bt4 + 64 + 16;
  if (!L3.ok) { R.flagged = true; R.fail_stage = 3; return; }
  // ---------------- Bob settles his side ----------------
  for (long v = 0; v < M1; ++v) {
    const uint32_t d = dec3[v];
    if (fl1[v] == 2) {
      int hit = -1, cnt = 0;
      for (int i : elB[v]) if (f(i) == d) { hit = i; cnt++; }
      if (cnt == 1) assigned[hit] = 1;
    } else if (des[v] >= 0 && dflag[des[v]] == 3 && elB[v].size() <= 80) {
      int h1 = -1, h2 = -1, cnt = 0;
      for (size_t x = 0; x < elB[v].size(); ++x)
        for (size_t y = x + 1; y < elB[v].size(); ++y)
          if ((f(elB[v][x]) ^ f(elB[v][y])) == d) { h1 = elB[v][x]; h2 = elB[v][y]; cnt++; }
      if (cnt == 1) assigned[h1] = assigned[h2] = 1;
    }
  }
  vector<unsigned char> left(M1, 0);
  for (long i = 0; i < NT; ++i) {
    const bool missing = inB(i) && !(inA(i) && !removedA[i]);   // an element of Bob's that her sums lack
    if (assigned[i] && !missing) R.wrong_assign++;
    if (removedA[i] && i < n) R.wrong_rem++;
    if (missing && !assigned[i]) { R.res_s++; if (left[cell1[i]] < 250) left[cell1[i]]++; }
    if (inA(i) && !inB(i) && !removedA[i]) { R.res_x++; if (left[cell1[i]] < 250) left[cell1[i]]++; }
  }
  long npair = 0;
  for (long v = 0; v < M1; ++v) {
    if (left[v] == 0) continue;
    R.nleft++;
    if (left[v] == 2) npair++;
    else R.nhard++;
  }
  if ((double)npair > nhat) {   // the cube sums were too short: a top-up
    R.tops++; R.msgs += 2;
    R.btop += ceil(C.eta4 * ((double)npair - nhat) * T) + 32;
  }
  // ---------------- message 4 : B -> A, her leftover elements; message 5 : acknowledgement ----------------
  R.bres = log2c((double)M1, (double)R.nleft) + (double)R.nleft * (ceil(log2(gB + 2)) + 6);
  if (R.nhard > 0) {   // cells with one or with three and more leftover elements: one more exchange (MODELLED)
    R.msgs += 2;
    R.btop += (double)R.nhard * 3 * (T + 20) + 64;
  }
  R.b4 = R.bres + 64 + 16;
  R.b5 = 64 + 16;
  R.msgs += 2;
  if (R.wrong_assign > 0 || R.wrong_rem > 0) { R.flagged = true; R.fail_stage = 5; return; }
  R.ok = true;
}

static Result run_trial(const Params &P, const CP &C, u64 seed) {
  auto t0 = chrono::steady_clock::now();
  auto done = [&](Result &R) { R.secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count(); return R; };
  Result R;
  Rng rng{seed};
  const long n = P.n, a = P.a, b = P.b, NA = n + a, NB = n + b, NT = n + a + b;
  vector<u64> eid(NT);
  if (!g_keys.empty()) eid = g_keys;
  else
    for (auto &x : eid) x = rng.next();
  auto inA = [&](long i) { return i < n + a; };
  auto inB = [&](long i) { return i < n || i >= n + a; };
  const u64 h1s = rng.next(), h2s = rng.next(), h3s = rng.next(), s1 = rng.next(), s2 = rng.next(), s3 = rng.next();
  // Alice's estimates of a and b: they set the size of message 1 only
  double fa = P.est * P.est_a, fb = P.est * P.est_b;
  if (P.est_a_abs > 0) fa = P.est_a_abs / max(1.0, (double)a);
  if (P.est_b_abs > 0) fb = P.est_b_abs / max(1.0, (double)b);
  const double aA = max(0.5, a * fa) * (1 + P.margin), bA = max(0.5, b * fb) * (1 + P.margin);

  // ---------------- message 1 : A -> B, coarse counts ----------------
  const long M1 = max<long>(64, llround(C.x1 * max(aA, bA)));
  R.M1 = M1;
  vector<int> cell1(NT);
  vector<uint16_t> c1A(M1, 0), c1B(M1, 0);
  for (long i = 0; i < NT; ++i) {
    cell1[i] = (int)(((__uint128_t)mix64(eid[i] ^ h1s) * (u64)M1) >> 64);
    if (inA(i)) c1A[cell1[i]]++;
    if (inB(i)) c1B[cell1[i]]++;
  }
  double pkA[4], pk[4];
  dist4(aA / M1, bA / M1, pkA);
  for (int k = 0; k < 4; ++k) if (pkA[k] > 0) R.H1 -= (double)M1 * pkA[k] * log2(pkA[k]);
  R.l1 = (long)ceil(C.eta1 * R.H1);
  // Bob's priors: the true rates stand in for his re-estimate (a - b is known to him exactly, a + b follows
  // from the weight of the syndrome to a few per cent, as in fpdf.cpp)
  const double la = (double)a / M1, lb = (double)b / M1;
  dist4(la, lb, pk);
  vector<unsigned char> fl1;
  {
    vector<float> pp(M1, (float)(pk[1] + pk[2])), pm(M1, (float)(pk[3] + pk[2]));
    for (long v = 0; v < M1; ++v) if (c1B[v] == 0) pm[v] = (float)pk[2];
    R.t1 = tab_decode(P, "T1", s1, C.kd1, R.l1, c1A, c1B, pp, pm, {}, fl1, seed ^ 0x11);
  }
  R.b1 = (double)R.l1 + 32 + 64 + 16;
  R.btop += (double)(R.t1.rows - R.l1) + 32.0 * R.t1.tops;
  R.tops += R.t1.tops;
  R.msgs = 1 + 2 * R.t1.tops;
  if (!R.t1.ok) { R.flagged = true; R.fail_stage = 1; return done(R); }
  if (C.stage <= 1) { R.ok = true; return done(R); }

  // ---------------- message 2 : B -> A, the up cells and a sketch of his elements there ----------------
  vector<int> des(M1, -1);       // index of a designated cell (up cells first, then the "2" cells)
  vector<int> dcell;             // designated cells
  for (long v = 0; v < M1; ++v) if (fl1[v] == 1) { des[v] = (int)dcell.size(); dcell.push_back((int)v); }
  R.nU1 = (long)dcell.size();
  for (long v = 0; v < M1; ++v) if (fl1[v] == 3) { des[v] = (int)dcell.size(); dcell.push_back((int)v); }
  R.nU2 = (long)dcell.size() - R.nU1;
  for (long v = 0; v < M1; ++v) R.nD1 += (fl1[v] == 2);
  const long nd = (long)dcell.size();
  R.bdes = log2c((double)M1, (double)R.nU1) + log2c((double)(M1 - R.nU1), (double)R.nU2) + 64;
  if (C.fine) {
    fine_levels(P, C, R, n, a, b, eid, cell1, c1B, fl1, des, dcell, la, lb, h2s, s2, seed);
    return done(R);
  }
  const double gB = (double)NB / (double)M1;
  const long F2 = max<long>(8, (long)ceil(C.c2 * (gB + 1)));
  const long M2 = nd * F2;
  R.M2 = M2;
  const double q20 = la * la / (la * la + lb * lb + 1e-300);
  auto cell2 = [&](long i) { return (long)des[cell1[i]] * F2 + (long)(((__uint128_t)mix64(eid[i] ^ h2s) * (u64)F2) >> 64); };
  vector<char> removedA(NT, 0);
  vector<char> dflag(nd, 0);     // Alice's flag per designated cell: 0 resolved, 1 tie, 2 unresolved, 3 "2" cell of type (0,2)
  vector<unsigned char> fl2;
  if (nd > 0) {
    vector<uint16_t> c2S(M2, 0), c2R(M2, 0);
    for (long i = 0; i < NT; ++i) {
      if (des[cell1[i]] < 0) continue;
      const long z = cell2(i);
      if (inB(i)) c2S[z]++;
      if (inA(i)) c2R[z]++;
    }
    vector<float> pp(M2), pm(M2, 0.f);
    vector<GroupSpec> groups;
    const float pf1 = (float)max(1e-7, la * lb / 2 / (double)F2), pf2 = (float)min(0.3, max(1e-7, 2 * (1 - q20) / (double)F2));
    const double p21 = max(1e-4, la * lb / 2);
    for (long j = 0; j < nd; ++j) {
      const bool two = (j >= R.nU1);
      GroupSpec g;
      for (long z = j * F2; z < (j + 1) * F2; ++z) {
        pp[z] = two ? pf2 : pf1;
        if (two && c2R[z] == 0) pm[z] = (float)max(1e-6, (double)pf2 * pf2);   // both of his on one fine cell
        if (c2R[z] > 0) { g.cells.push_back((int)z); g.lw.push_back((float)log((double)c2R[z])); }
      }
      if (two) g.pi = {(float)(1 - q20), 1e-4f, (float)q20, 1e-6f};
      else g.pi = {1e-6f, (float)(1 - p21), (float)p21, 1e-8f};
      const int o = c1B[dcell[j]];
      if (two) R.H2 += h2(q20) + q20 * log2c(o + 2.0, 2.0) + (1 - q20) * 2 * log2((double)F2);
      else R.H2 += log2(o + 1.0);
      if (C.grp) groups.push_back(move(g));
      else
        for (int z : g.cells) pm[z] = (float)min(0.45, (two ? 2 * q20 : 1.0) * c2R[z] / (o + 1.0));
    }
    R.H2 += (double)R.nU1 * F2 * h2(pf1);
    if (!C.grp) R.H2 += (double)R.nU1 * 1.4427;   // without the factors the code has to pay for a Bernoulli source
    R.l2 = (long)ceil(C.eta2 * R.H2) + 16;
    R.t2 = tab_decode(P, "T2", s2, C.kd2, R.l2, c2S, c2R, pp, pm, groups, fl2, seed ^ 0x22);
    R.btop += (double)(R.t2.rows - R.l2) + 32.0 * R.t2.tops;
    R.tops += R.t2.tops;
    R.msgs += 2 * R.t2.tops;
    if (!R.t2.ok) { R.b2 = R.bdes + R.l2 + 64 + 16 + 64; R.msgs += 1; R.flagged = true; R.fail_stage = 2; return done(R); }
    // Alice reads the decode cell by cell
    vector<char> rem(M2, 0);
    for (long j = 0; j < nd; ++j) {
      const bool two = (j >= R.nU1);
      int nminus = 0, nplus = 0, nboth = 0;
      long zs[2] = {-1, -1};
      for (long z = j * F2; z < (j + 1) * F2; ++z) {
        if (fl2[z] == 2) { if (nminus < 2) zs[nminus] = z; nminus++; }
        else if (fl2[z] == 1) nplus++;
        else if (fl2[z] == 3) nboth++;
      }
      const int need = two ? 2 : 1;
      if (nminus == need && nplus == 0 && nboth == 0) {
        bool tie = false;
        for (int t = 0; t < need; ++t) { rem[zs[t]] = 1; if (c2R[zs[t]] > 1) tie = true; }
        dflag[j] = tie ? 1 : 0;
      } else if (two && nminus == 0 && (nplus == 2 || nboth == 1)) dflag[j] = 3;
      else dflag[j] = 2;
      R.ntie += (dflag[j] == 1);
      R.nunres += (dflag[j] == 2);
    }
    for (long i = 0; i < n + a; ++i)
      if (des[cell1[i]] >= 0 && rem[cell2(i)]) removedA[i] = 1;
  }
  R.b2 = R.bdes + (double)R.l2 + 64 + 16 + 64;
  R.msgs += 1;
  if (C.stage <= 2) { R.ok = true; return done(R); }

  stage3_gray(P, C, R, n, a, b, eid, cell1, c1B, fl1, des, dflag, removedA, la, lb, h3s, s3, seed);
  return done(R);
}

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
  double s = 0;
  for (auto &x : out) s += x.second;
  for (auto &x : out) x.second /= s;
  return out;
}

int main(int argc, char **argv) {
  Params P;
  CP C;
  P.giveup = 60; P.iters = 500;
  C.kd1s = "2:0.3428,3:0.2505,5:0.1609,6:0.0706,8:0.0672,12:0.0143,16:0.0185,20:0.0481,30:0.0171,50:0.0098,100:0.0003";
  C.kd2s = "2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116";
  C.kd3s = "2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116";
  C.kdLs = "2:0.3237,3:0.3395,7:0.1962,8:0.0262,16:0.0265,20:0.0527,50:0.0343,70:0.0008";
  for (int i = 1; i < argc; ++i) {
    string s = argv[i];
    size_t eq = s.find('=');
    if (eq == string::npos) continue;
    string k = s.substr(0, eq), v = s.substr(eq + 1);
    if (k == "n") P.n = atol(v.c_str());
    else if (k == "a") P.a = atol(v.c_str());
    else if (k == "b") P.b = atol(v.c_str());
    else if (k == "x1") C.x1 = atof(v.c_str());
    else if (k == "c2") C.c2 = atof(v.c_str());
    else if (k == "c3") C.c3 = atof(v.c_str());
    else if (k == "c3n") C.c3n = atof(v.c_str());
    else if (k == "bg3") C.bg3 = atoi(v.c_str());
    else if (k == "mf") C.mf = atoi(v.c_str());
    else if (k == "grp3") C.grp3 = atoi(v.c_str());
    else if (k == "eta1") C.eta1 = atof(v.c_str());
    else if (k == "eta2") C.eta2 = atof(v.c_str());
    else if (k == "eta3") C.eta3 = atof(v.c_str());
    else if (k == "eta4") C.eta4 = atof(v.c_str());
    else if (k == "kd1") C.kd1s = v;
    else if (k == "kd2") C.kd2s = v;
    else if (k == "kd3") C.kd3s = v;
    else if (k == "grp") C.grp = atoi(v.c_str());
    else if (k == "pi2") C.pi2 = atof(v.c_str());
    else if (k == "stage") C.stage = atoi(v.c_str());
    else if (k == "fine") C.fine = atoi(v.c_str());
    else if (k == "T") C.T = atoi(v.c_str());
    else if (k == "etaL") C.etaL = atof(v.c_str());
    else if (k == "sigL") C.sigL = atof(v.c_str());
    else if (k == "lminL") C.lminL = atof(v.c_str());
    else if (k == "kdL") C.kdLs = v;
    else if (k == "kdS") C.kdSs = v;
    else if (k == "lsmall") C.lsmall = atol(v.c_str());
    else if (k == "fin_maxu") P.fin_maxu = atoi(v.c_str());
    else if (k == "ge_lev") P.ge_lev = atoi(v.c_str());
    else if (k == "iters") P.iters = atoi(v.c_str());
    else if (k == "giveup") P.giveup = atoi(v.c_str());
    else if (k == "trials") P.trials = atoi(v.c_str());
    else if (k == "threads") P.threads = atoi(v.c_str());
    else if (k == "verbose") P.verbose = atoi(v.c_str());
    else if (k == "topup") P.topup = atof(v.c_str());
    else if (k == "topup_max") P.topup_max = atoi(v.c_str());
    else if (k == "ge") P.ge = atoi(v.c_str());
    else if (k == "ge_maxu") P.ge_maxu = atoi(v.c_str());
    else if (k == "ge_maxunsat") P.ge_maxunsat = atol(v.c_str());
    else if (k == "eps_min") P.eps_min = atof(v.c_str());
    else if (k == "est") P.est = atof(v.c_str());
    else if (k == "est_a") P.est_a = atof(v.c_str());
    else if (k == "est_b") P.est_b = atof(v.c_str());
    else if (k == "margin") P.margin = atof(v.c_str());
    else if (k == "damp") P.damp = atof(v.c_str());
    else if (k == "omp") P.omp = atoi(v.c_str());
    else if (k == "keys") P.keys = v;
    else if (k == "est_a_abs") P.est_a_abs = atof(v.c_str());
    else if (k == "est_b_abs") P.est_b_abs = atof(v.c_str());
    else if (k == "extend") P.extend = atoi(v.c_str());
    else if (k == "skip") P.skip = atoi(v.c_str());
    else if (k == "seed") P.seed = strtoull(v.c_str(), 0, 10);
    else { fprintf(stderr, "unknown option %s\n", k.c_str()); return 1; }
  }
  C.kd1 = parse_kd(C.kd1s); C.kd2 = parse_kd(C.kd2s); C.kd3 = parse_kd(C.kd3s);
  C.kdL = parse_kd(C.kdLs); C.kdS = parse_kd(C.kdSs);
  if (!P.keys.empty()) {
    FILE *kf = fopen(P.keys.c_str(), "rb");
    char mg[8];
    int64_t h[3];
    if (!kf || fread(mg, 1, 8, kf) != 8 || memcmp(mg, "FPDFKEYS", 8) != 0 || fread(h, sizeof h[0], 3, kf) != 3) {
      fprintf(stderr, "keys: cannot read %s\n", P.keys.c_str());
      return 1;
    }
    P.n = (long)h[0]; P.a = (long)h[1]; P.b = (long)h[2];
    g_keys.resize((size_t)(h[0] + h[1] + h[2]));
    if (fread(g_keys.data(), 8, g_keys.size(), kf) != g_keys.size()) { fprintf(stderr, "keys: short file %s\n", P.keys.c_str()); return 1; }
    fclose(kf);
  }
  g_omp = max(1, P.omp);
  vector<Result> res(P.trials);
  atomic<int> next{0};
  vector<thread> th;
  for (int t = 0; t < P.threads; ++t)
    th.emplace_back([&]() {
      for (;;) {
        int i = next++;
        if (i >= P.trials) break;
        res[i] = run_trial(P, C, P.seed * 1000003ULL + (u64)(i + P.skip) * 7919ULL + 4242);
        if (P.verbose) {
          auto &r = res[i];
          fprintf(stderr, "t%d ok=%d stage=%d msgs=%d KB=%.3f %.0fs | M1 %ld l1 %ld (H %.0f) bp %ld/%ld top %d | U1 %ld U2 %ld D1 %ld | M2 %ld l2 %ld (H %.0f) bp %ld/%ld top %d tie %ld unres %ld | M3 %ld l3 %ld (H %.0f) bp %ld/%ld top %d ge %d | res s %ld x %ld (nh %.1f) wrong %ld/%ld\n",
                  i, (int)r.ok, r.fail_stage, r.msgs, r.bits() / 8000, r.secs, r.M1, r.l1, r.H1, r.t1.u0, r.t1.w0, r.t1.tops, r.nU1, r.nU2, r.nD1,
                  r.M2, r.l2, r.H2, r.t2.u0, r.t2.w0, r.t2.tops, r.ntie, r.nunres, r.M3, r.l3, r.H3, r.t3.u0, r.t3.w0, r.t3.tops, r.t3.ge, r.res_s, r.res_x, r.nh, r.wrong_assign, r.wrong_rem);
        }
      }
    });
  for (auto &t : th) t.join();
  int ok = 0, flagged = 0, fs[6] = {0, 0, 0, 0, 0, 0}, tops = 0, t1 = 0, t2 = 0, t3 = 0, ge = 0;
  double bits = 0, b1 = 0, b2 = 0, b3 = 0, b4 = 0, b5 = 0, bt = 0, bdes = 0, bflag = 0, bt4 = 0, bres = 0, msgs = 0, secs = 0;
  double l1 = 0, l2 = 0, l3 = 0, H1 = 0, H2 = 0, H3 = 0, ntie = 0, nunres = 0, ress = 0, resx = 0, it = 0;
  double E2 = 0, Hh2 = 0, rows2 = 0, E3 = 0, Hh3 = 0, rows3 = 0, nleft = 0, nhard = 0, raw2 = 0;
  map<int, int> mh;
  for (auto &r : res) {
    ok += r.ok; flagged += r.flagged; fs[r.fail_stage]++;
    tops += r.tops; t1 += r.t1.tops; t2 += r.t2.tops; t3 += r.t3.tops; ge += r.t1.ge + r.t2.ge + r.t3.ge;
    bits += r.bits(); b1 += r.b1; b2 += r.b2; b3 += r.b3; b4 += r.b4; b5 += r.b5; bt += r.btop;
    bdes += r.bdes; bflag += r.bflag; bt4 += r.bt4; bres += r.bres;
    msgs += r.msgs; secs += r.secs; l1 += r.l1; l2 += r.l2; l3 += r.l3; H1 += r.H1; H2 += r.H2; H3 += r.H3;
    ntie += r.ntie; nunres += r.nunres; ress += r.res_s; resx += r.res_x; it += r.t1.iters + r.t2.iters + r.t3.iters;
    E2 += r.E2; Hh2 += r.Hh2; rows2 += r.rows2; E3 += r.E3; Hh3 += r.Hh3; rows3 += r.rows3; nleft += r.nleft; nhard += r.nhard; raw2 += r.raw2;
    mh[r.msgs]++;
  }
  const double T = P.trials;
  const double lb = (lchoose((double)(P.n + P.a), (double)P.a) + lchoose((double)(P.n + P.b), (double)P.b)) / log(2.0);
  string mhs = "{";
  for (auto &kv : mh) { char buf[40]; snprintf(buf, sizeof buf, "%s\"%d\":%d", mhs.size() > 1 ? "," : "", kv.first, kv.second); mhs += buf; }
  mhs += "}";
  printf("{\"proto\":\"c2f\",\"kb_bits\":8000,\"n\":%ld,\"a\":%ld,\"b\":%ld,\"x1\":%.1f,\"c2\":%.1f,\"c3\":%.1f,\"eta1\":%.3f,\"eta2\":%.3f,\"eta3\":%.3f,\"eta4\":%.2f,\"grp\":%d,\"damp\":%.2f,"
         "\"margin\":%.3f,\"seed\":%llu,\"trials\":%d,\"ok\":%d,\"flagged\":%d,\"fail_t1\":%d,\"fail_t2\":%d,\"fail_t3\":%d,\"fail_final\":%d,"
         "\"avg_KB\":%.4f,\"lb_KB\":%.4f,\"over_lb\":%.4f,\"avg_msgs\":%.2f,\"msgs_hist\":%s,\"tops\":%d,\"top_t1\":%d,\"top_t2\":%d,\"top_t3\":%d,\"ge\":%d,"
         "\"KB_m1\":%.4f,\"KB_m2\":%.4f,\"KB_m3\":%.4f,\"KB_m4\":%.4f,\"KB_m5\":%.4f,\"KB_top\":%.4f,\"KB_des\":%.4f,\"KB_flag\":%.4f,\"KB_t4model\":%.4f,\"KB_left\":%.4f,"
         "\"fine\":%d,\"T\":%d,\"etaL\":%.3f,\"sigL\":%.1f,\"E2\":%.0f,\"Hh2\":%.0f,\"rows2\":%.0f,\"E3\":%.0f,\"Hh3\":%.0f,\"rows3\":%.0f,\"nleft\":%.1f,\"nhard\":%.2f,\"raw2\":%.1f,\"kdL\":\"%s\",\"l1\":%.0f,\"l2\":%.0f,\"l3\":%.0f,\"H1\":%.0f,\"H2\":%.0f,\"H3\":%.0f,\"ntie\":%.1f,\"nunres\":%.2f,\"res_s\":%.1f,\"res_x\":%.1f,\"iters\":%.0f,\"secs\":%.1f,"
         "\"kd1\":\"%s\",\"kd2\":\"%s\",\"kd3\":\"%s\"}\n",
         P.n, P.a, P.b, C.x1, C.c2, C.c3, C.eta1, C.eta2, C.eta3, C.eta4, C.grp, P.damp, P.margin, (unsigned long long)P.seed, P.trials, ok, flagged, fs[1], fs[2], fs[3], fs[5],
         bits / T / 8000, lb / 8000, bits / T / lb, msgs / T, mhs.c_str(), tops, t1, t2, t3, ge,
         b1 / T / 8000, b2 / T / 8000, b3 / T / 8000, b4 / T / 8000, b5 / T / 8000, bt / T / 8000, bdes / T / 8000, bflag / T / 8000, bt4 / T / 8000, bres / T / 8000,
         C.fine, C.T, C.etaL, C.sigL, E2 / T, Hh2 / T, rows2 / T, E3 / T, Hh3 / T, rows3 / T, nleft / T, nhard / T, raw2 / T, C.kdLs.c_str(),
         l1 / T, l2 / T, l3 / T, H1 / T, H2 / T, H3 / T, ntie / T, nunres / T, ress / T, resx / T, it / T, secs / T,
         C.kd1s.c_str(), C.kd2s.c_str(), C.kd3s.c_str());
  return 0;
}
