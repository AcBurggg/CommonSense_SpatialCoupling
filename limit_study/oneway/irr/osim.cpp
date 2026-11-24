// osim.cpp -- simulator of one-way set reconciliation (A is a subset of B) with a one-bit-per-row sketch.
//
// THE METHOD (REPORT.md, Part 1)
//   Alice sends M*1_A mod 2 as it is (l bits, one per row), |A| (32 bits) and a 64-bit check of A.
//   Bob computes the same bits for B and XORs: y = M*x mod 2, where x marks the d = |B| - |A| elements of B
//   that Alice lacks (the "missing" elements). Finding x from y is syndrome decoding of an LDPC code, so Bob
//   runs BP and then one exact finishing step; the set size d and the 64-bit check confirm the answer.
//   M is defined by hashing: element j takes k_j distinct rows, and k_j itself is drawn from a fixed mix
//   (`kdist`, picked by pick_mix.py), so both sides build the same column for an element without knowing the
//   other's set.
//
// WHAT ONE RUN (run_trial) DOES
//   1. Build M (every element's rows) and y.                                section "instance"
//   2. BP (sum-product on log-likelihood ratios) until every row is
//      satisfied or progress stops.                                         lambda run_bp
//   3. If BP's answer is not exact: finishing step(s).                      lambda evaluate
//      With one=1 that is ef_finish alone, in its ef_uni form: declare a set of elements unknown, keep BP's
//      answer for the rest, solve the rows exactly for the unknown ones (peeling, then inactivation and a
//      small dense elimination), let the set size and the check choose among the free columns. With ef_cw=1
//      the step also finds an answer that is a candidate plus one closed chain of two-row elements.
//   4. The fallback when the check still fails: a second BP attempt that
//      costs no bits (retry > 0), then a second message, either more rows
//      of the same sketch (topup > 0) or a check block (topup_chk > 0).     end of run_trial
//   main() runs the trials on threads and prints one JSON line with counts, cost and the limit (the cost /
//   limit ratio and every JSON key are explained just before the printf at the end of main).
//
// SECTIONS IN ORDER
//   random numbers (sm64, Rng) - Params (every option) - Chain/CH (the chains compared by cmp=1) - Result
//   (what one trial reports) - Graph (M in sparse form) - run_trial: instance, run_bp_rows (BP with bpl=1),
//   run_bp, count_wrong, then the
//   finishing steps finish, ge_finish, finish2, cyc_finish, ef_finish, then diag_wrong, evaluate, the call
//   sequence and the top-up loop - main: options, threads, JSON output.
//
// WHICH OPTIONS ARE THE METHOD
//   The method:  kdist, ratio, n, d, iters, giveup, one=1 (= fin=0 cyc=0 ge=0 ef=1 ef_uni=1). Where half of
//                B is different: iters=1 giveup=1 (BP does nothing) with ef_dense=64 and one=1 (or ef=3, the
//                erasure finish alone without ef_uni): exact solving without BP. At very sparse rates (n/d
//                around 1,000 and above): damp=0.5, because undamped BP oscillates on rows that hold hundreds
//                of elements and often never starts.
//                Since 2026-11-23 also ef_cw=1 (closed chains, NOTES_ERASURE.md section 10). It is off by
//                default, and one=1 does not switch it on, so that the runs recorded before stay reproducible.
//   The fallback (NOTES_2026-11-23.md sections 1 and 2): when the check fails, Bob asks for a second
//                message. topup=0.01: 1 % more rows of the same sketch, for a run in which BP did not get
//                going. topup_chk=0.01: a check block of 1 % of the rows in which every element takes one
//                row, for a run in which BP converged and a few elements are wrong. With both given Bob
//                picks the kind from the number of unsatisfied rows; up to topup_max requests. retry=0.5:
//                before asking, BP once more from the beginning with damping 0.5 (no bits). All off by
//                default.
//   Speed (NOTES_2026-11-23.md section 3): bpl=1 keeps BP's messages in row order (the same BP, 2.6 times
//                faster at the paper's first point), bpt=<threads> splits one BP run over threads. Neither
//                changes the method; bpl=1 changes the messages in their last digits, so the recorded runs,
//                made without it, are reproduced with bpl=0 (the default).
//   Real keys:   keys=<part file> keys_side=a|b reads the elements of B from a file (n and d come from it) and
//                builds every element's rows from a hash of its id; see main and runs/real1.sh.
//   Kept for comparison, not part of the method (recorded experiments and the chain comparison use them):
//                fin (flip search `finish`), ge (elimination `ge_finish`, with `finish2`), cyc (cycle finish
//                `cyc_finish`), ef=1/2 without ef_uni, ef_fam, cmp (chain comparison), topup_k, guess,
//                matrix=sc/wfrac (spatial coupling), fast=0 (double-precision BP), dscale.
//   Diagnosis only:  verbose (1: one line per finishing attempt and a description of failed runs; 2: BP
//                progress every 10 iterations), skip (re-run one trial of a batch).
//   NB: fin=1 is the default, so a run without one=1 still does the flip search.
//
// THE SIMULATION SHORTCUT
//   The missing elements are always elements 0..d-1 (x_j = 1 exactly for j < d); the hashing makes their
//   position irrelevant. "wrong == 0" (no element decided differently from the truth) stands for what Bob
//   actually tests: the decided set has d elements and the 64-bit check agrees. The finishing step of the
//   method (ef_finish with ef_uni) uses the truth for nothing else. The older step ge_finish (comparison
//   only) decides from the truth whether an answer is within a list instead of listing it; marked there.
//
// Origin: same random numbers and instances for the same seed as the first probe (../theory/modq_probe.cpp).
// Build: g++ -O3 -march=native -ffast-math -std=c++17 -o osim osim.cpp -lpthread   (runs/bin.sh)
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
#include <iterator>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
using namespace std;
typedef uint64_t u64;

// ======================================================================================== random numbers
// sm64 is the splitmix64 step: it advances x and returns a well-mixed 64-bit value. It serves both as the
// random generator (Rng) and as a hash (the column lookup of `finish`, the dense rows of ef_finish).
static inline u64 sm64(u64 &x) {
  u64 z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}
struct Rng {
  u64 s;
  u64 next() { return sm64(s); }
  u64 below(u64 n) { return (u64)(((__uint128_t)next() * n) >> 64); }       // uniform in 0..n-1
  double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }      // uniform in [0,1), 53 bits
};
// Real keys (option keys=<file>): the 64-bit ids of the elements of B, the missing ones first. Empty for a
// generated instance. With keys, an element's weight and rows come from a hash of its id and the seed, as in
// a real run; the elements, and which of them are missing, are then the same in every trial.
static vector<u64> g_keys;
// The short list of the finishing step (ef_finish, more than 22 free columns): how often it was called, how
// often it gave the answer, and how often it disagreed with what the true answer says it should find (the
// simulator's self-check). main prints the three on stderr when the list was used.
static atomic<long> g_list_calls{0}, g_list_hits{0}, g_list_mism{0};

// ======================================================================================== options
// Every field is a command-line option of the same name (name=value, parsed in main). Words used below:
//   row = one bit of the sketch; column = one element of B; weight of a column = its number of rows;
//   LLR = BP's log-likelihood ratio log P(present)/P(missing) for an element: large positive = surely in A,
//   negative = decided missing, small |LLR| = uncertain; unsatisfied row = a row whose parity under Bob's
//   current decision differs from y.
struct Params {
  // --- the instance and the sketch
  long n = 101000, d = 1000;   // n = |B|, d = number of missing elements (|B| - |A|, known to Bob exactly)
  int k = 4;                   // column weight for every element when no kdist is given
  double ratio = 10;           // rows per missing element: l = round(ratio * d). Scripts set it from cost/limit.
  double wfrac = 0.05;         // matrix=sc only: an element's rows lie in a window of wfrac*l rows (coupling)
  double damp = 0;             // BP message damping: new = (1-damp)*computed + damp*old. 0 = none, the usual
                               // setting; 0.5 at very sparse rates (n/d around 1,000 and above)
  double dscale = 1.0;         // BP's prior assumes dscale*d missing elements (1 = the true d; comparison only)
  string matrix = "uniform";   // "uniform": rows anywhere in the sketch (the method); "sc": spatial coupling
  int iters = 300;             // most BP iterations
  int trials = 8, threads = 8;
  int verbose = 0;             // 1: a line per finishing attempt and failed-run descriptions; 2: also BP progress
  int giveup = 40;             // stop BP when the count of unsatisfied rows has made no new minimum for this
                               // many iterations (BP has stalled)
  int skip = 0;  // first trial index (to re-run one trial of a batch)
  int fast = 1;  // 1 = float/vectorised BP sweeps, 0 = the reference probe's double arithmetic
  int bpt = 1;   // threads inside one BP run: every sweep of an iteration is split over them (for one large
                 // run at a time; with several trials in parallel keep 1 and use `threads`)
  int bpl = 0;   // 1 = BP with the messages stored by row (run_bp_rows): the same BP, 1.4 to 2.6 times faster
                 // on the instances measured; messages differ from bpl=0 in their last digits
  // --- flip search `finish` (comparison only; on by default, one=1 turns it off)
  int fin = 1;                 // 1: run the flip search after BP
  int fin_depth = 4;           // most elements flipped together
  int fin_maxu = 60;           // run it only with at most this many unsatisfied rows; also prunes the search
  long fin_nodes = 4000000;    // search budget (nodes)
  double fin_llr = 10.0;       // only elements with |LLR| <= fin_llr are flipped
  // --- top-ups: a second message with more rows (comparison only)
  double topup = 0;  // fraction of l appended per top-up round
  int topup_max = 3; // most top-up rounds
  int topup_k = 0;   // rows an element takes inside a top-up block when it joins it (0 = one row)
  // --- the fallback's second kind of message: a check block (see the end of run_trial)
  double topup_chk = 0;        // rows of the first check block as a fraction of l (every further one is twice
                               // the one before); 0 = no check blocks
  double topup_chk_u = 0.001;  // with topup > 0 as well: a check block is asked for when at most 8 rows, or
                               // this fraction of the rows, are unsatisfied; otherwise more rows of the sketch
  double retry = 0;            // > 0: when BP and the finishing step have failed, BP is run once more from
                               // the beginning with this damping before anything is asked for (0 = no)
  // --- guess-and-restart (comparison only)
  int guess = 0;     // guess-and-restart: number of least reliable elements (in unsatisfied rows) to try
  int guess_iters = 60, guess_maxu = 80;   // BP iterations per guess; most unsatisfied rows to try it at all
  // --- cycle finish `cyc_finish` (comparison only)
  int cyc = 0;       // cycle finish over the weight-2 columns when every row is satisfied but the set is wrong
  int cyc_max = 22;  // at most this many independent cycles are combined (2^cyc_max candidates)
  // --- erasure finish `ef_finish`: with ef_uni=1 this is the one finishing step of the method
  int ef = 0;        // erasure finish: a class of columns is solved exactly, the others keep their BP decision
                     // (1 = after the other finishing steps, 2 = before them, 3 = instead of them)
  int ef_w = 100000; // largest column weight that may be treated as unknown
  int ef_imax = 12000;   // most inactivated columns (size of the dense system that is eliminated)
  double ef_mem = 1000;  // most memory for the core's row expressions, MB
  int ef_free = 22;  // at most this many free columns are combined (2^ef_free candidates)
  int ef_o1 = 4000;  // with more free columns than that: this many are also tried one at a time
  int ef_fam = 0;    // 1: also the second family of unknown sets (see ef_finish; comparison only)
  int ef_uni = 0;    // 1: the erasure finish as the only finishing step (its ladder then includes the sets of ge_finish)
  int ef_cw = 0;     // 1 (with ef_uni): also accept "a candidate plus one closed chain of two-row elements"
  int ef_dense = 0;  // extra rows (at most 128) in which every element takes part with probability 1/2; sent
                     // with the sketch and counted in the cost; used where half of B is different (ef=3)
  long ef_maxunsat = 1000000000L;   // run the erasure finish only with at most this many unsatisfied rows
  // --- chain comparison
  int cmp = 0;       // 1: chain comparison (see CH[] and run_trial)
  // --- LLR-based elimination `ge_finish` (comparison only)
  int ge = 0;        // Gaussian-elimination finish over the uncertain elements (1 = on)
  int ge_maxu = 6000;            // most unknowns; a larger set ends the step
  int ge_free = 12;              // not used; parsed so that older scripts still run
  int ge_sets = 16;              // information sets per candidate set (the first by reliability, the rest random)
  int ge_o2 = 1200, ge_o3 = 128; // pairs / triples of free columns are listed when there are at most this many
  int ge_kw = 3, ge_s2 = 6;      // structural candidates: columns of weight <= ge_kw near the unsatisfied rows
                                 // (two levels when at most ge_s2 rows are unsatisfied, else one).
                                 // ef_uni uses the same two values for its own unknown sets.
  long ge_maxunsat = 3000;       // run it only with at most this many unsatisfied rows
  u64 seed = 1;
  // the mix: (weight, fraction of elements) pairs; option format kdist=2:0.41,3:0.3,20:0.29
  vector<pair<int, double>> kdist;
};

// ======================================================================================== chain comparison
// The chains of finishing steps that cmp=1 runs, each from the same BP result: flip search (fin), cycle finish
// (cyc), LLR-based elimination (ge, with the two-stage repair finish2 when fin is on too), erasure finish (ef),
// and the one step (ef with ef_uni). The order of CH fixes the order of the JSON arrays cmp_ok and cmp_secs.
struct Chain { const char *name; int fin, cyc, ge, ef, uni; };
static const Chain CH[] = {
  {"flip+ge", 1, 0, 1, 0, 0},            // the chain that was in use before the erasure finish existed
  {"flip+cycle+ge", 1, 1, 1, 0, 0},
  {"flip+cycle+ge+erasure", 1, 1, 1, 1, 0},
  {"erasure", 0, 0, 0, 1, 0},
  {"flip+erasure", 1, 0, 0, 1, 0},
  {"ge+erasure", 0, 0, 1, 1, 0},
  {"flip+ge+erasure", 1, 0, 1, 1, 0},
  {"ge", 0, 0, 1, 0, 0},
  {"one step", 0, 0, 0, 1, 1},           // the erasure finish with ef_uni=1 as the only step
};
static const int NCH = (int)(sizeof(CH) / sizeof(CH[0]));

// ======================================================================================== one trial's outcome
struct Result {
  bool ok = false;      // exact set found (after every step that ran)
  bool silent = false;  // every row satisfied but the set wrong; the 64-bit check catches it, the run fails
  bool ok_bp = false;   // BP alone was exact
  int iters = 0, topups = 0;   // BP iterations (all calls together); top-up rounds used
  long unsat = 0, wrong = 0;   // unsatisfied rows and wrongly decided elements, current / final
  long unsat_bp = -1, wrong_bp = -1;   // the same right after BP
  long fin_list = 0;    // largest candidate list of a finishing step (max_list in the JSON)
  long fin_nodes = 0;   // search nodes of the flip search
  // which step settled the run: flip search, its codeword form (cw), guess-and-restart, elimination, cycles
  bool fin_used = false, fin_ok = false, cw_ok = false, guess_ok = false, ge_ok = false, cyc_ok = false;
  long cyc_dim = 0, cyc_core = 0;   // cycle finish: independent cycles; columns in the 2-core
  bool ef_ok = false;               // the erasure finish settled the run
  bool ef_chain = false;            // ... through a closed chain (ef_cw=1)
  int chk_rounds = 0;               // check blocks asked for (they are counted in topups as well)
  bool retried = false, retry_ok = false;   // a second BP attempt was made (retry > 0); it made the run exact
  double bp_secs = 0;               // seconds inside BP (all calls together)
  int cmp_mask = 0;                 // cmp=1: bit c set when chain CH[c] made the run exact
  double cmp_secs[NCH] = {0};       // cmp=1: seconds per chain
  // erasure finish, for the unknown set that succeeded: weight bound w, LLR bound T, attempts, core columns,
  // free columns (dim), elements fixed by the first peeling, unknowns (L), inactivated columns, seconds
  int ef_w = 0, ef_tries = 0;
  float ef_T = 0;
  long ef_core = 0, ef_dim = 0, ef_forced = 0, ef_L = 0, ef_inact = 0;
  double ef_secs = 0;
  // elimination finish, when it succeeded: unknowns, free columns, number of free columns the answer flips
  // (order), information sets used, LLR bound T
  long ge_u = 0, ge_freedim = 0;
  int ge_order = 0, ge_sets = 0;
  float ge_T = 0;
  int guesses = 0;                  // BP restarts made by guess-and-restart
  double bits = 0, secs = 0;        // bits sent (sketch + 96 + dense rows + top-ups); wall time
};
// Runs fn(lo, hi) over [0, N) on T threads, in contiguous pieces (bounds at multiples of 16). With T <= 1 it
// is one plain call, so a single-thread run executes exactly the loops it always did.
template <class F> static void par_for(int T, long N, F fn) {
  if (T <= 1 || N < 4096) { fn(0L, N); return; }
  const long step = ((N + T - 1) / T + 15) / 16 * 16;
  vector<thread> th;
  for (long lo = step; lo < N; lo += step) th.emplace_back([&fn, lo, step, N] { fn(lo, min(N, lo + step)); });
  fn(0L, min(N, step));
  for (auto &t : th) t.join();
}

// log of the binomial coefficient C(n, k); the limit is lchoose(n, d) / log 2 bits
static double lchoose(double n, double k) { return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1); }

// ======================================================================================== the matrix M
// M in sparse form, stored both ways. Edge e is one (element, row) pair, a one in M.
//   by element: element j's rows are vrow[voff[j]] .. vrow[voff[j+1]-1]    (edges grouped by element)
//   by row:     row i's edges are cedge[coff[i]] .. cedge[coff[i+1]-1]      (edge numbers, for BP's row pass)
// Many steps also build evar[e] = the element of edge e.
struct Graph {
  long n = 0, l = 0, E = 0;   // elements, rows, edges
  vector<long> voff;   // n+1
  vector<int> vrow;    // E
  vector<long> coff;   // l+1
  vector<int> cedge;   // E
  // fills coff/cedge from voff/vrow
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

// ======================================================================================== one trial
// Builds one instance from `seed`, decodes it and reports. Everything after the instance is a set of lambdas
// that share the decoder state declared below (hard, hs, syn, totv, the BP messages and R).
static Result run_trial(const Params &P0, u64 seed) {
  Params P = P0;   // a copy: the chain comparison switches the finishing steps on and off
  auto t0 = chrono::steady_clock::now();
  // ---------------------------------------------------------------------------- instance: M and y
  Rng rng{seed};
  const long n = P.n, d = P.d;
  long l = llround(P.ratio * d);   // rows of the sketch
  int kmax = P.k;
  double kavg = P.k;
  if (!P.kdist.empty()) { kavg = 0; for (auto &kd : P.kdist) { kmax = max(kmax, kd.first); kavg += kd.first * kd.second; } }
  long W = max<long>(kmax, llround(P.wfrac * l));   // coupling window in rows (matrix=sc only)
  if (W > l) W = l;
  const bool sc = (P.matrix == "sc");
  Graph G;
  G.n = n; G.l = l;
  G.voff.assign(n + 1, 0);
  G.vrow.reserve((size_t)n * (size_t)(kavg + 1));
  vector<int> tmp(kmax + 64);   // the rows of the element being built (to avoid a row twice)
  // Every element draws its weight k from the mix, then k distinct rows uniformly (in a real run both come
  // from hashing the element; here from one random stream, which is equivalent). With keys= they do come
  // from a hash of the element: its own stream, started from its id and the seed.
  const bool keyed = !g_keys.empty();
  for (long j = 0; j < n; ++j) {
    Rng er{0};
    if (keyed) { u64 x = g_keys[j] ^ seed; er.s = sm64(x); }
    Rng &g = keyed ? er : rng;
    int k = P.k;
    if (!P.kdist.empty()) {
      double u = g.uni(), acc = 0;
      k = P.kdist.back().first;
      for (auto &kd : P.kdist) {
        acc += kd.second;
        if (u < acc) { k = kd.first; break; }
      }
    }
    long base = 0, span = l;
    if (sc) { base = (long)g.below(l - W + 1); span = W; }
    for (int t = 0; t < k; ++t) {
      int r;
      bool dup;
      do {
        r = (int)(base + (long)g.below(span));
        dup = false;
        for (int u = 0; u < t; ++u) if (tmp[u] == r) dup = true;
      } while (dup);
      tmp[t] = r;
      G.vrow.push_back(r);
    }
    G.voff[j + 1] = (long)G.vrow.size();
  }
  G.build_checks();
  vector<unsigned char> deg0(n);   // base column weight of every element (for degree-proportional top-ups)
  for (long j = 0; j < n; ++j) deg0[j] = (unsigned char)min<long>(255, G.voff[j + 1] - G.voff[j]);
  const long l0 = l;
  // syn = y = M*x mod 2, the XOR of Alice's and Bob's sketches: the parity of the missing elements (0..d-1)
  // in every row
  vector<char> syn(l, 0);
  for (long j = 0; j < d; ++j)
    for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) syn[G.vrow[e]] ^= 1;

  // ---------------------------------------------------------------------------- decoder state
  // LLRs are log P(present)/P(missing); the prior L0 says "missing with probability d/n".
  const double dp = d * P.dscale;
  const float L0 = (float)log((n - dp) / dp);
  vector<float> v2c(G.E, L0), c2v(G.E, 0.f);   // BP messages per edge: element to row, row to element
  vector<char> hard(n, 0);    // Bob's current decision: 1 = missing. The finishing steps change it in place.
  vector<char> hs;            // parity of the decided-missing elements per row; row i is unsatisfied when
                              // hs[i] != syn[i]. Kept in step with `hard` by every step.
  vector<float> totv(n, L0);  // BP's total LLR per element after the last iteration (its reliability)
  vector<double> tv(G.E);     // scratch for the double-precision BP pass (fast=0)
  Result R;
  R.bits = (double)l + 64 + 32 + P.ef_dense;   // sketch + 64-bit check + |A| (32 bits) + dense rows
  float damp = (float)P.damp;   // BP damping in use (a second attempt and later fallback rounds raise it)
  Rng trng{seed ^ 0x5bd1e995ULL};   // separate stream for the top-up rows, so they do not shift the instance
  vector<pair<long, long>> chk_blocks;   // row ranges [first, end) of the check blocks sent so far (fallback)

  // ---------------------------------------------------------------------------- BP
  // Sum-product BP on the parity checks y = M x, in the tanh form: a row tells each of its elements
  // 2 atanh( (-1)^y_i * prod of tanh(v/2) over the row's other elements ). Each iteration does the row pass
  // and then the element pass, which also sets the decision `hard` (missing when the total LLR is negative),
  // the parities `hs` and the count of unsatisfied rows. BP stops when every row is satisfied, after
  // max_iters, or when the count has made no new minimum for P.giveup iterations (stalled).
  vector<float> tvf, xbuf;      // scratch for the float row pass: tanh per edge, then the outgoing value
  vector<float> bias(n, 0.f);   // per-element prior offset (used by guess-and-restart only)
  vector<int> rvar;             // threaded BP only: the element of every edge, in row order
  // bpl=1: the same BP with another layout in memory (faster, see NOTES_2026-11-23.md section 3). The
  // row-to-element messages are kept in row order, and per element only the total LLR: what an element sends
  // to a row is its total minus what that row sent, as in the element pass of run_bp. A row then reads its
  // own messages in sequence and looks up one total per edge, and the new totals are summed up while the rows
  // are written, so no pass jumps around in an array that has one entry per edge. The rows are cut into C
  // chunks of about equal size; a chunk adds its messages into its own array of sums, and the totals are
  // those arrays added in chunk order. C does not depend on the number of threads (bpt; at most C are used),
  // so neither does the result. Against run_bp the sums are taken in another order: the messages differ in
  // their last digits and a run on the edge can end differently, which is why this is an option.
  // On entry the messages come from c2v; on exit v2c, c2v and totv are written back in the layout by element
  // that the finishing steps and the fallback use.
  vector<float> crow, csum;     // bpl=1: the messages in row order; the C arrays of sums, one after the other
  vector<int> rpos;             // bpl=1: the element of every edge, in row order
  auto run_bp_rows = [&](int max_iters) {
    const auto tbp0 = chrono::steady_clock::now();
    const long E = G.E, L = G.l;
    {
      vector<int> evar(E);
      for (long j = 0; j < n; ++j)
        for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) evar[e] = (int)j;
      rpos.resize(E);
      for (long a = 0; a < E; ++a) rpos[a] = evar[G.cedge[a]];
    }
    const int C = E >= 200000 ? 12 : 1;
    vector<long> cb(C + 1, L);   // chunk c is rows cb[c] .. cb[c+1]-1
    cb[0] = 0;
    for (int c = 1; c < C; ++c) cb[c] = lower_bound(G.coff.begin(), G.coff.begin() + L + 1, E * c / C) - G.coff.begin();
    const int T = max(1, min(P.bpt, C));
    hs.assign(L, 0);
    xbuf.resize(E);
    crow.resize(E);
    csum.assign((size_t)C * (size_t)n, 0.f);
    const int *ce = G.cedge.data(), *rv = rpos.data();
    float *px = xbuf.data(), *pr = crow.data(), *pt = totv.data();
    for (long a = 0; a < E; ++a) pr[a] = c2v[ce[a]];
    for (long j = 0; j < n; ++j) {
      float tot = L0 + bias[j];
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) tot += c2v[e];
      pt[j] = tot;
    }
    // the row pass of one chunk, a few rows at a time so that the sweeps stay in the cache
    auto chunk = [&](int c) {
      float *ac = csum.data() + (size_t)c * (size_t)n;
      const long iend = cb[c + 1];
      for (long i = cb[c]; i < iend;) {
        long i1 = i + 1;
        const long A0 = G.coff[i];
        while (i1 < iend && G.coff[i1 + 1] - A0 <= 16384) ++i1;
        const long A1 = G.coff[i1];
        for (long a = A0; a < A1; ++a) {   // element-to-row message: total minus this row's own, clipped
          float v = pt[rv[a]] - pr[a];
          if (v > 35) v = 35;
          if (v < -35) v = -35;
          px[a] = v;
        }
        for (long a = A0; a < A1; ++a) px[a] = tanhf(0.5f * px[a]);
        for (long r = i; r < i1; ++r) {
          const long a0 = G.coff[r], a1 = G.coff[r + 1];
          double prod = syn[r] ? -1.0 : 1.0;
          for (long a = a0; a < a1; ++a) {
            float t = px[a];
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
        for (long a = A0; a < A1; ++a) px[a] = logf((1.0f + px[a]) / (1.0f - px[a]));
        if (damp > 0) for (long a = A0; a < A1; ++a) pr[a] = (1 - damp) * px[a] + damp * pr[a];
        else for (long a = A0; a < A1; ++a) pr[a] = px[a];
        for (long a = A0; a < A1; ++a) ac[rv[a]] += pr[a];
        i = i1;
      }
    };
    long best_unsat = (long)1 << 60;
    int best_it = 0;
    for (int it = 1; it <= max_iters; ++it) {
      if (T <= 1) {
        for (int c = 0; c < C; ++c) chunk(c);
      } else {
        atomic<int> next{0};
        auto work = [&] { for (int c; (c = next++) < C;) chunk(c); };
        vector<thread> th;
        for (int t = 1; t < T; ++t) th.emplace_back(work);
        work();
        for (auto &t : th) t.join();
      }
      // new totals and decisions; the arrays of sums are cleared on the way
      par_for(T, n, [&](long j0, long j1) {
        for (long b0 = j0; b0 < j1; b0 += 4096) {
          const long b1 = min(j1, b0 + 4096);
          for (long j = b0; j < b1; ++j) pt[j] = L0 + bias[j];
          for (int c = 0; c < C; ++c) {
            float *ac = csum.data() + (size_t)c * (size_t)n;
            for (long j = b0; j < b1; ++j) { pt[j] += ac[j]; ac[j] = 0.f; }
          }
          for (long j = b0; j < b1; ++j) hard[j] = pt[j] < 0;
        }
      });
      atomic<long> us{0};
      par_for(T, L, [&](long r0, long r1) {
        long cnt = 0;
        for (long i = r0; i < r1; ++i) {
          char p = 0;
          for (long a = G.coff[i]; a < G.coff[i + 1]; ++a) p ^= hard[rv[a]];
          hs[i] = p;
          cnt += (p != syn[i]);
        }
        us += cnt;
      });
      const long unsat = us;
      R.iters++;
      R.unsat = unsat;
      if (P.verbose >= 2 && (it % 10 == 0 || unsat == 0)) {
        long wrong = 0;
        for (long j = 0; j < n; ++j) wrong += (hard[j] != (j < d));
        fprintf(stderr, "it %d unsat %ld wrong %ld\n", it, unsat, wrong);
      }
      if (unsat == 0) break;
      if (unsat < best_unsat) { best_unsat = unsat; best_it = it; }
      if (P.giveup > 0 && it - best_it >= P.giveup) break;
    }
    for (long a = 0; a < E; ++a) c2v[ce[a]] = pr[a];
    for (long j = 0; j < n; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) {
        float v = pt[j] - c2v[e];
        if (v > 35) v = 35;
        if (v < -35) v = -35;
        v2c[e] = v;
      }
    R.bp_secs += chrono::duration<double>(chrono::steady_clock::now() - tbp0).count();
  };
  auto run_bp = [&](int max_iters) {
    if (P.bpl > 0 && P.fast) { run_bp_rows(max_iters); return; }
    const auto tbp0 = chrono::steady_clock::now();
    long best_unsat = (long)1 << 60;
    int best_it = 0;
    hs.assign(G.l, 0);
    if (P.fast) { tvf.resize(G.E); xbuf.resize(G.E); }
    // bpt > 1: every sweep of an iteration is split over bpt threads (par_for). Within a sweep the rows, and
    // the elements, do not depend on each other, so the arithmetic per row and per element is the same as
    // with one thread. Small instances and the double path stay on one thread.
    const int T = (P.fast && P.bpt > 1 && G.E >= 200000) ? P.bpt : 1;
    if (T > 1 && (long)rvar.size() != G.E) {
      vector<int> evar(G.E);
      for (long j = 0; j < n; ++j)
        for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) evar[e] = (int)j;
      rvar.resize(G.E);
      for (long a = 0; a < G.E; ++a) rvar[a] = evar[G.cedge[a]];
    }
    for (int it = 1; it <= max_iters; ++it) {
      // -- row pass: new row-to-element messages c2v. The tanh values are kept away from 0 (so the division
      //    by an edge's own factor works) and the result away from +-1 (so the log stays finite).
      if (P.fast) {
        // float path: two contiguous transcendental sweeps (auto-vectorised), gathers/scatters in between
        const long E = G.E;
        const float *pv = v2c.data();
        float *pt = tvf.data();
        par_for(T, E, [&](long lo, long hi) { for (long e = lo; e < hi; ++e) pt[e] = tanhf(0.5f * pv[e]); });
        float *px = xbuf.data();
        const int *ce = G.cedge.data();
        par_for(T, G.l, [&](long r0, long r1) {
          for (long i = r0; i < r1; ++i) {
            const long a0 = G.coff[i], a1 = G.coff[i + 1];
            double prod = syn[i] ? -1.0 : 1.0;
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
        });
        par_for(T, E, [&](long lo, long hi) { for (long a = lo; a < hi; ++a) px[a] = logf((1.0f + px[a]) / (1.0f - px[a])); });
        float *pc = c2v.data();
        if (damp > 0) par_for(T, E, [&](long lo, long hi) { for (long a = lo; a < hi; ++a) pc[ce[a]] = (1 - damp) * px[a] + damp * pc[ce[a]]; });
        else par_for(T, E, [&](long lo, long hi) { for (long a = lo; a < hi; ++a) pc[ce[a]] = px[a]; });
      } else   // double path (fast=0): the reference probe's arithmetic, kept for comparison
      for (long i = 0; i < G.l; ++i) {
        double prod = 1.0;
        for (long a = G.coff[i]; a < G.coff[i + 1]; ++a) {
          int e = G.cedge[a];
          double t = tanh(0.5 * (double)v2c[e]);
          if (fabs(t) < 1e-12) t = (t < 0 ? -1e-12 : 1e-12);
          tv[e] = t;
          prod *= t;
        }
        const double sg = syn[i] ? -1.0 : 1.0;
        for (long a = G.coff[i]; a < G.coff[i + 1]; ++a) {
          int e = G.cedge[a];
          double x = sg * prod / tv[e];
          if (x > 0.999999999999) x = 0.999999999999;
          if (x < -0.999999999999) x = -0.999999999999;
          float c = (float)(log1p(x) - log1p(-x));
          c2v[e] = damp > 0 ? (1 - damp) * c + damp * c2v[e] : c;
        }
      }
      // -- element pass: total LLR = prior + all incoming messages; the message back to a row leaves that
      //    row's own message out and is clipped to +-35 so that no message becomes certain.
      //    With one thread the parities hs are updated here, element by element; with several, in a pass
      //    over the rows afterwards (two elements of different threads may share a row).
      if (T <= 1) std::fill(hs.begin(), hs.end(), 0);
      par_for(T, n, [&](long j0, long j1) {
        for (long j = j0; j < j1; ++j) {
          float tot = L0 + bias[j];
          for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) tot += c2v[e];
          for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) {
            float v = tot - c2v[e];
            if (v > 35) v = 35;
            if (v < -35) v = -35;
            v2c[e] = v;
          }
          hard[j] = tot < 0;
          totv[j] = tot;
          if (T <= 1 && hard[j])
            for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) hs[G.vrow[e]] ^= 1;
        }
      });
      long unsat = 0;
      if (T <= 1) {
        for (long i = 0; i < G.l; ++i) unsat += (hs[i] != syn[i]);
      } else {
        atomic<long> us{0};
        const int *rv = rvar.data();
        par_for(T, G.l, [&](long r0, long r1) {
          long c = 0;
          for (long i = r0; i < r1; ++i) {
            char p = 0;
            for (long a = G.coff[i]; a < G.coff[i + 1]; ++a) p ^= hard[rv[a]];
            hs[i] = p;
            c += (p != syn[i]);
          }
          us += c;
        });
        unsat = us;
      }
      R.iters++;
      R.unsat = unsat;
      if (P.verbose >= 2 && (it % 10 == 0 || unsat == 0)) {
        long wrong = 0;
        for (long j = 0; j < n; ++j) wrong += (hard[j] != (j < d));
        fprintf(stderr, "it %d unsat %ld wrong %ld\n", it, unsat, wrong);
      }
      if (unsat == 0) break;
      if (unsat < best_unsat) { best_unsat = unsat; best_it = it; }
      if (P.giveup > 0 && it - best_it >= P.giveup) break;
    }
    R.bp_secs += chrono::duration<double>(chrono::steady_clock::now() - tbp0).count();
  };
  // elements decided differently from the truth (0 stands for "set size d and the check agrees")
  auto count_wrong = [&]() {
    long wrong = 0;
    for (long j = 0; j < n; ++j) wrong += (hard[j] != (j < d));
    return wrong;
  };
  // ============================================================================ OLDER FINISHING STEPS
  // finish, ge_finish, finish2 and cyc_finish are KEPT FOR COMPARISON, NOT PART OF THE METHOD. They run only
  // with fin=1 (the default!), ge=1 or cyc=1, so that recorded experiments and the chain comparison (cmp=1)
  // still run. The method's finishing step is ef_finish with ef_uni=1, further down. NOTES_ERASURE.md
  // section 7 shows that it settles at least as many runs as these four together on 561 runs; section 10
  // has the one kind of error it missed (closed chains of two-row elements) and how it covers it now.
  // Every step returns true when it made the decision exact, and then leaves hard/hs in the exact state.

  // Flip search (fin=1). Returns true if the truth is among the weight-d solutions found.
  // cw = false: BP ended with a few unsatisfied rows. Depth-first search: take the first unsatisfied row, flip
  //   one of its uncertain elements (|LLR| <= fin_llr), recompute which rows are unsatisfied, repeat up to
  //   fin_depth flips. Every flip set that satisfies all rows is listed; the set size and the check choose.
  // cw = true: all rows are satisfied but the weight is not d (or the hash fails): the decision differs from
  //   the truth by a low-weight codeword (e.g. a triangle of weight-2 columns); search for it directly.
  // pick >= 0: used by finish2; apply listed solution number `pick` whatever its weight.
  auto finish = [&](bool cw, int pick = -1) -> bool {
    R.fin_used = true;
    vector<int> evar(G.E);
    for (long j = 0; j < n; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) evar[e] = (int)j;
    vector<int> U;   // the unsatisfied rows (sorted)
    for (long i = 0; i < G.l; ++i) if (hs[i] != syn[i]) U.push_back((int)i);
    long ones = 0;
    for (long j = 0; j < n; ++j) ones += hard[j];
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
        // prune: a branch with more than fin_maxu unsatisfied rows is not followed
        if ((long)nxt.size() > (long)P.fin_maxu) continue;
        path.push_back(v);
        dfs(nxt, depth + 1);
        path.pop_back();
      }
    };
    if (!cw) dfs(U, 0);
    else {
      // BP is confident in the wrong member of a tiny codeword (positive feedback on the cycle), so no LLR
      // filter here: enumerate every codeword of weight 2 or 3 that contains a decided-1 variable v.
      // The smallest row of v lies in exactly one other member u; the third member is found by column lookup.
      auto colkey = [&](const vector<int> &rows) {
        u64 h = 0x243f6a8885a308d3ULL;
        for (int r : rows) { u64 x = h ^ (u64)(r + 1); h = sm64(x); }
        return h;
      };
      auto sorted_col = [&](long j, vector<int> &out) {
        out.assign(G.vrow.begin() + G.voff[j], G.vrow.begin() + G.voff[j + 1]);
        sort(out.begin(), out.end());
      };
      unordered_multimap<u64, int> cmap;
      cmap.reserve((size_t)(n * 1.3));
      vector<int> rv, ru, nx, rw;
      for (long j = 0; j < n; ++j) { sorted_col(j, rv); cmap.emplace(colkey(rv), (int)j); }
      for (long v = 0; v < n; ++v) {
        if (!hard[v]) continue;
        sorted_col(v, rv);
        const int r = rv[0];
        for (long a = G.coff[r]; a < G.coff[r + 1]; ++a) {
          const int u = evar[G.cedge[a]];
          if (u == (int)v) continue;
          sorted_col(u, ru);
          nx.clear();
          set_symmetric_difference(rv.begin(), rv.end(), ru.begin(), ru.end(), back_inserter(nx));
          ++nodes;
          if (nx.empty()) { vector<int> s2 = {(int)v, u}; sort(s2.begin(), s2.end()); sols.push_back(s2); continue; }
          auto range = cmap.equal_range(colkey(nx));
          for (auto it = range.first; it != range.second; ++it) {
            const int w = it->second;
            if (w == (int)v || w == u) continue;
            sorted_col(w, rw);
            if (rw == nx) { vector<int> s3 = {(int)v, u, w}; sort(s3.begin(), s3.end()); sols.push_back(s3); }
          }
        }
      }
    }
    R.fin_nodes = nodes;
    sort(sols.begin(), sols.end());
    sols.erase(unique(sols.begin(), sols.end()), sols.end());
    if (pick >= 0) {   // first stage of the two-stage repair: satisfy every row, whatever the weight
      if (pick >= (int)sols.size()) return false;
      for (int v : sols[pick]) {
        hard[v] ^= 1;
        for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) hs[G.vrow[e]] ^= 1;
      }
      R.unsat = 0;
      return true;
    }
    // keep the solutions that give exactly d ones; the one with no wrong element left is what the check accepts
    long valid = 0;
    int good = -1;
    const long wrong0 = count_wrong();
    for (size_t s = 0; s < sols.size(); ++s) {
      long w = ones, wr = wrong0;
      for (int v : sols[s]) {
        w += hard[v] ? -1 : 1;
        wr += (hard[v] != (v < d)) ? -1 : 1;
      }
      if (w != d) continue;
      ++valid;
      if (wr == 0) good = (int)s;
    }
    R.fin_list = valid;
    if (good >= 0) {
      for (int v : sols[good]) {
        hard[v] ^= 1;
        for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) hs[G.vrow[e]] ^= 1;
      }
      R.unsat = 0;
      return true;
    }
    return false;
  };
  // Elimination finish (ge=1; comparison only): information-set decoding restricted to a candidate set U (the
  // "BP+OSD" recipe, OSD = ordered-statistics decoding, with random information sets). Everything outside U
  // keeps its BP decision.
  //   U    = elements with |LLR| < T, plus the light columns (weight <= ge_kw) near the unsatisfied rows
  //          whatever their LLR.
  //   GE   = Gaussian elimination of "every row satisfied" over U in some column order. The first independent
  //          columns become pivots; the dependent ("free") columns keep their BP decision in the base solution.
  //   list = base solution, then the solutions with 1, 2 (and, if there are few free columns, 3) free columns
  //          flipped. A listed solution of weight d that passes the 64-bit hash is the answer.
  //   The first order is "least reliable first" (classic OSD). BP can be CONFIDENTLY wrong inside a trapping
  //   set, which puts the wrong elements among the free columns; so further information sets use random
  //   column orders (Lee-Brickell). If nothing passes, T is raised.
  // SIMULATION SHORTCUT: the simulation computes how many free columns of the TRUE solution differ from the BP
  // decision and accepts when that number is within the list; R.fin_list records how many candidates the list
  // holds. (The matrix A below is only brought to row-echelon form, enough to find the free columns.)
  auto ge_finish = [&]() -> bool {
    const float Ts[] = {5, 8, 11, 14, 17, 20, 24};   // LLR bounds T, tried in turn
    vector<int> evar(G.E);
    for (long j = 0; j < n; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) evar[e] = (int)j;
    vector<int> rid(G.l, -1);
    vector<char> inU(n, 0), rseen(G.l, 0);
    long tested = 0;
    Rng sr{seed ^ 0x7f4a7c15ULL};
    for (float T : Ts) {
      // U = the uncertain elements (|LLR| < T) ...
      vector<pair<float, int>> ord;
      for (long j = 0; j < n; ++j) if (fabsf(totv[j]) < T) { inU[j] = 1; ord.push_back({fabsf(totv[j]), (int)j}); }
      long nstruct = 0;
      // ... plus the light columns next to an unsatisfied row (one or two levels out), whatever their LLR
      if (P.ge_kw > 0) {
        vector<int> frontier, touched;
        for (long i = 0; i < G.l; ++i) if (hs[i] != syn[i]) { frontier.push_back((int)i); rseen[i] = 1; touched.push_back((int)i); }
        const int levels = (R.unsat <= P.ge_s2) ? 2 : 1;
        for (int lev = 0; lev < levels; ++lev) {
          vector<int> next;
          for (int r : frontier)
            for (long a = G.coff[r]; a < G.coff[r + 1]; ++a) {
              const int v = evar[G.cedge[a]];
              if (G.voff[v + 1] - G.voff[v] > P.ge_kw) continue;
              if (!inU[v]) { inU[v] = 1; ord.push_back({fabsf(totv[v]), v}); ++nstruct; }
              for (long e = G.voff[v]; e < G.voff[v + 1]; ++e)
                if (!rseen[G.vrow[e]]) { rseen[G.vrow[e]] = 1; touched.push_back(G.vrow[e]); next.push_back(G.vrow[e]); }
            }
          frontier.swap(next);
        }
        for (int r : touched) rseen[r] = 0;
      }
      const int nu = (int)ord.size();
      const bool toobig = (nu > P.ge_maxu);
      bool found = false, consistent = false, cover = true;
      long nfree = 0, outside = 0, order = -1, best_order = 1 << 20;
      int nr = 0, sets = 0;
      if (nu > 0 && !toobig) {
        sort(ord.begin(), ord.end());   // least reliable first
        vector<int> U(nu);
        for (int c = 0; c < nu; ++c) U[c] = ord[c].second;
        // the rows that touch U (rid: row -> its index in `rows`); every unsatisfied row must be among them
        // (cover), else no change inside U can satisfy it. `outside`: wrong elements outside U (truth).
        vector<int> rows;
        for (int v : U)
          for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) {
            const int r = G.vrow[e];
            if (rid[r] < 0) { rid[r] = (int)rows.size(); rows.push_back(r); }
          }
        for (long i = 0; i < G.l && cover; ++i) if (hs[i] != syn[i] && rid[i] < 0) cover = false;
        nr = (int)rows.size();
        for (long j = 0; j < n; ++j) outside += (!inU[j] && hard[j] != (j < d));
        // A: one bit row per row of M restricted to U, columns 0..nu-1, plus a last bit (rb) = "unsatisfied now";
        // W words per row. Flipping a set S of U satisfies every row iff the columns of S sum to that last bit.
        const int W = (nu + 1 + 63) / 64;
        const u64 rb = (u64)1 << (nu & 63);
        vector<u64> A;
        for (int set = 0; cover && set < P.ge_sets && !found; ++set) {
          if (set > 0) {   // random column order
            for (int c = nu - 1; c > 0; --c) swap(U[c], U[(int)sr.below((u64)c + 1)]);
          }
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
          ++sets;
          consistent = true;
          for (int i = row; i < nr && consistent; ++i) if (A[(size_t)i * W + (nu >> 6)] & rb) consistent = false;
          if (!consistent) break;   // (does not depend on the column order)
          nfree = nu - row;
          // the list Bob would go through: the base solution, single, pair and triple flips of free columns
          const double f = (double)nfree;
          tested += 1 + nfree + (nfree <= P.ge_o2 ? (long)(f * (f - 1) / 2) : 0) + (nfree <= P.ge_o3 ? (long)(f * (f - 1) * (f - 2) / 6) : 0);
          if (outside != 0) break;  // (Bob would go through all sets; none can succeed)
          // order = free columns where the truth differs from BP; the answer is in the list when order is small.
          // On success the truth is applied directly (simulation shortcut).
          order = 0;
          for (int c = 0; c < nu; ++c) if (isfree[c] && hard[U[c]] != (U[c] < d)) ++order;
          best_order = min(best_order, order);
          if (order <= 1 || (order == 2 && nfree <= P.ge_o2) || (order == 3 && nfree <= P.ge_o3)) {
            for (int c = 0; c < nu; ++c) {
              const int v = U[c];
              if (hard[v] != (v < d)) {
                hard[v] ^= 1;
                for (long e = G.voff[v]; e < G.voff[v + 1]; ++e) hs[G.vrow[e]] ^= 1;
              }
            }
            R.unsat = 0;
            R.ge_u = nu; R.ge_freedim = nfree; R.ge_T = T; R.ge_order = (int)order; R.ge_sets = sets;
            found = true;
          }
        }
        for (int r : rows) rid[r] = -1;
      }
      if (P.verbose >= 1)
        fprintf(stderr, "  ge T=%g: U %d (%ld structural) rows %d cover %d consistent %d free %ld | wrong outside U %ld | %d sets, best order %ld -> %s\n",
                T, nu, nstruct, nr, (int)cover, (int)consistent, nfree, found ? 0 : outside, sets, best_order == (1 << 20) ? -1 : best_order,
                found ? "solved" : (toobig ? "too big" : "no"));
      for (auto &o : ord) inU[o.second] = 0;
      if (found) { R.fin_list = max(R.fin_list, tested); return true; }
      if (toobig) break;
    }
    return false;
  };
  // Two-stage repair (ge=1 with fin=1; comparison only): (1) a few flips that satisfy every row, whatever the
  // weight; (2) a light codeword that restores the weight (BP decided the wrong member of a small cycle
  // somewhere else). Tries the first 8 listed flip sets of stage 1.
  auto finish2 = [&]() -> bool {
    const vector<char> shard = hard, shs = hs;
    const long sunsat = R.unsat;
    for (int k = 0; k < 8; ++k) {
      if (!finish(false, k)) break;
      if (count_wrong() == 0 || finish(true)) return true;
      hard = shard; hs = shs; R.unsat = sunsat;
    }
    hard = shard; hs = shs; R.unsat = sunsat;
    return false;
  };
  // Cycle finish (cyc=1; comparison only). Every row is satisfied but the set is wrong (its size is not d, or the 64-bit
  // check fails): the decision differs from the truth by a codeword. With many weight-2 columns the usual
  // codewords are cycles of weight-2 columns (a column is an edge between its two rows; twins, i.e. two
  // columns on the same pair of rows, are the shortest). Flipping a whole cycle leaves every row satisfied and
  // BP is confident in the side with fewer ones, so the LLR-based finishing steps do not see it. All cycles
  // lie in the 2-core of the weight-2 graph, which is small: take a cycle basis and try every combination.
  auto cyc_finish = [&]() -> bool {
    const long L = G.l;
    vector<int> ea, eb, ev;
    for (long j = 0; j < n; ++j)
      if (G.voff[j + 1] - G.voff[j] == 2) { ea.push_back(G.vrow[G.voff[j]]); eb.push_back(G.vrow[G.voff[j] + 1]); ev.push_back((int)j); }
    const long m = (long)ev.size();
    vector<int> deg(L, 0);
    for (long e = 0; e < m; ++e) { deg[ea[e]]++; deg[eb[e]]++; }
    vector<long> off(L + 1, 0);
    for (long i = 0; i < L; ++i) off[i + 1] = off[i] + deg[i];
    vector<int> adj(2 * m);
    {
      vector<long> pos(off.begin(), off.end() - 1);
      for (long e = 0; e < m; ++e) { adj[pos[ea[e]]++] = (int)e; adj[pos[eb[e]]++] = (int)e; }
    }
    long wrong = count_wrong();
    auto toggle = [&](const vector<int> &c) {
      for (int v : c) { wrong += (hard[v] == (char)(v < d)) ? 1 : -1; hard[v] ^= 1; }
    };
    // two unsatisfied rows: first flip the shortest chain of weight-2 columns that joins them (it satisfies
    // both), then go on as below
    vector<int> pathv;
    int pu = -1, pv = -1;
    if (R.unsat == 2) {
      for (long i = 0; i < L; ++i) if (hs[i] != syn[i]) { if (pu < 0) pu = (int)i; else pv = (int)i; }
      if (pv < 0) return false;
      vector<int> bpar(L, -1), bpe(L, -1), bq{pu};
      vector<char> seen(L, 0);
      seen[pu] = 1;
      for (size_t h = 0; h < bq.size() && !seen[pv]; ++h) {
        const int r = bq[h];
        for (long a = off[r]; a < off[r + 1]; ++a) {
          const int e = adj[a];
          const int o = (ea[e] == r) ? eb[e] : ea[e];
          if (!seen[o]) { seen[o] = 1; bpar[o] = r; bpe[o] = e; bq.push_back(o); }
        }
      }
      if (!seen[pv]) return false;
      for (int x = pv; x != pu; x = bpar[x]) pathv.push_back(ev[bpe[x]]);
      toggle(pathv);
      if (wrong == 0) { hs[pu] ^= 1; hs[pv] ^= 1; R.unsat = 0; return true; }
    } else if (R.unsat != 0) return false;
    auto give_up = [&]() { if (!pathv.empty()) toggle(pathv); return false; };
    auto success = [&]() { if (!pathv.empty()) { hs[pu] ^= 1; hs[pv] ^= 1; R.unsat = 0; } return true; };
    // 2-core: remove rows of degree 1 until none is left
    vector<char> dead(m, 0);
    vector<int> st;
    for (long i = 0; i < L; ++i) if (deg[i] == 1) st.push_back((int)i);
    while (!st.empty()) {
      const int r = st.back(); st.pop_back();
      if (deg[r] != 1) continue;
      for (long a = off[r]; a < off[r + 1]; ++a) {
        const int e = adj[a];
        if (dead[e]) continue;
        dead[e] = 1;
        const int o = (ea[e] == r) ? eb[e] : ea[e];
        deg[r]--; deg[o]--;
        if (deg[o] == 1) st.push_back(o);
        break;
      }
    }
    long ncore = 0;
    for (long e = 0; e < m; ++e) ncore += !dead[e];
    R.cyc_core = ncore;
    if (ncore == 0) return give_up();
    // BFS forest of the core; every core edge outside the forest closes one cycle
    vector<int> par(L, -1), pare(L, -1), dep(L, -1), q;
    vector<char> intree(m, 0);
    for (long s0 = 0; s0 < L; ++s0) {
      if (deg[s0] <= 0 || dep[s0] >= 0) continue;
      dep[s0] = 0; q.clear(); q.push_back((int)s0);
      for (size_t h = 0; h < q.size(); ++h) {
        const int r = q[h];
        for (long a = off[r]; a < off[r + 1]; ++a) {
          const int e = adj[a];
          if (dead[e]) continue;
          const int o = (ea[e] == r) ? eb[e] : ea[e];
          if (o != r && dep[o] < 0) { dep[o] = dep[r] + 1; par[o] = r; pare[o] = e; intree[e] = 1; q.push_back(o); }
        }
      }
    }
    vector<vector<int>> cycles;
    for (long e = 0; e < m; ++e) {
      if (dead[e] || intree[e]) continue;
      vector<int> c{ev[e]};
      int u = ea[e], v = eb[e];
      while (u != v) {
        if (dep[u] >= dep[v]) { c.push_back(ev[pare[u]]); u = par[u]; }
        else { c.push_back(ev[pare[v]]); v = par[v]; }
      }
      cycles.push_back(c);
    }
    long dim = (long)cycles.size();
    R.cyc_dim = dim;
    if (dim == 0) return give_up();
    if (dim > P.cyc_max) {   // too many: keep the shortest
      sort(cycles.begin(), cycles.end(), [](const vector<int> &x, const vector<int> &y) { return x.size() < y.size(); });
      cycles.resize(P.cyc_max);
      dim = P.cyc_max;
    }
    // Gray code over the 2^dim combinations. "wrong == 0" stands for: the set has d elements and the 64-bit
    // check agrees (a real decoder tests the size first and the check only then; 2^22 candidates against a
    // 64-bit check leave a false accept at 2^-42).
    u64 gray = 0;
    for (u64 i = 1; i < (1ULL << dim); ++i) {
      const int b = __builtin_ctzll(i);
      toggle(cycles[b]);
      gray ^= (1ULL << b);
      if (wrong == 0) return success();
    }
    for (int b = 0; b < dim; ++b) if ((gray >> b) & 1) toggle(cycles[b]);
    return give_up();
  };
  // ============================================================================ THE FINISHING STEP: ef_finish
  // Erasure finish (ef >= 1). With ef_uni=1 (set by one=1) this is the one finishing step of the method
  // (REPORT.md step 5, NOTES_ERASURE.md sections 2 and 7). Without ef_uni it is the earlier form of the same
  // step, kept for comparison.
  //
  // Idea: declare a set U of elements unknown and keep BP's decision for every other element. "Every row
  // satisfied" is then a linear system over GF(2) in the unknowns, solved exactly, whatever BP's confidence:
  //   peel    a row with exactly one unknown fixes it; repeat (erasure decoding). What is left, the core, has
  //           at least two unknowns in every row. Every wrong set made of U-columns alone that satisfies all
  //           rows lies inside the core.
  //   core    inactivation decoding (as for Raptor codes): when no row has a single unknown, one column of a
  //           row with the fewest unknowns is set aside as a symbol ("inactivated") and peeling goes on; every
  //           peeled column is then an affine function of the inactivated ones. The rows that are left over
  //           give a dense system in the inactivated columns only, solved by Gauss-Jordan (least reliable
  //           columns as pivots). Its size is the number of inactivated columns, not the size of the core.
  //   list    the solutions are one particular answer plus any combination of the free columns (columns of
  //           the dense system without a pivot). Every combination is tried (2^free candidates, Gray code);
  //           the set size and the 64-bit check choose. With more than ef_free free columns the free columns
  //           are tried one at a time and the ef_free least reliable in every combination; the step is then
  //           not exhaustive.
  //
  // Which U (the "ladder", run at the end of ef_finish). Three families of unknown sets:
  //   family 0 (A): U(w, T) = columns of weight <= w, plus the columns with |LLR| < T. w runs over the weight
  //                 classes (largest weight of the mix, then the largest weights <= 30, 10, 6, 3, 2, then 0 =
  //                 "no weight class"), T over 40, 25, 15, 8, 0. The first set, w = largest weight, is
  //                 "every column" and uses nothing of BP.
  //   family 2 (C, ef_uni only): |LLR| < T for T = 5 .. 24, plus the light columns (weight <= ge_kw) next to an
  //                 unsatisfied row: the sets of ge_finish. Cheap, and what a stalled BP run needs.
  //   family 1 (B, ef_fam=1, comparison only): see below.
  //   ef_uni order: every column; then family 2, smallest set first; then the rest of family 0.
  //   Without ef_uni: family 0 from large to small (then family 1 if ef_fam=1).
  // Within family 0, a set whose system is contradictory, or whose candidates were all tried, rules out every
  // smaller set (fewer unknowns), so in the usual case only one set is solved.
  //
  // ef_uni also changes two rules inside: the column set aside when peeling stops is the one BP is surest of
  // (so the free columns end up reliable and the answer rarely flips more than a few of them), and with too
  // many free columns for a full list, answers that flip up to three free columns are found through the
  // 64-bit check (the short list, at the end of try_set).
  //
  // "wrong == 0" below stands for: the set has d elements and the 64-bit check agrees.
  auto ef_finish = [&]() -> bool {
    const auto tef0 = chrono::steady_clock::now();
    const long L = G.l;
    // weight classes of family 0: the distinct weights of the mix, largest first ...
    vector<int> wts;
    if (P.kdist.empty()) wts.push_back(P.k);
    else for (auto &kd : P.kdist) wts.push_back(kd.first);
    sort(wts.begin(), wts.end(), greater<int>());
    wts.erase(unique(wts.begin(), wts.end()), wts.end());
    const int wmax = wts[0];   // the largest weight: "weight <= wmax" is every column
    {
      // ... thinned to wmax and the largest weight at or below each of 30, 10, 6, 3, 2
      vector<int> cls{wmax};
      for (int cap : {30, 10, 6, 3, 2})
        for (int x : wts) if (x <= cap) { if (x < cls.back()) cls.push_back(x); break; }
      cls.push_back(0);   // no weight class: the uncertain columns only
      wts.swap(cls);
    }
    // family 0: weight <= w, or |LLR| < T                       (dense rates: light columns whatever BP says)
    // family 1 (ef_fam=1, off; comparison only): weight <= w and LLR < T, or |LLR| < 8, i.e. the light columns
    //           that are decided one or are not a confident zero. Tried for sparse rates, where all light
    //           columns outnumber the rows. It does not help: the uncertain light columns sit in the same rows,
    //           the core has more columns than rows and thousands of free columns (dx5.sh, n/d = 101).
    const vector<float> TsA{40, 25, 15, 8, 0}, TsB{35, 30, 27, 24, 20, 15};   // LLR bounds, families 0 and 1
    vector<int> clsB;
    for (int x : wts) if (x >= 2 && x <= 6) clsB.push_back(x);
    const vector<int> clsA = wts;
    // family 2 (ef_uni=1): |LLR| < T, or a column of weight <= ge_kw next to an unsatisfied row (and, with few
    //           unsatisfied rows, next to a row of such a column): the sets of ge_finish.
    //           structural[j] marks the second part; it does not depend on T, so it is computed once here.
    vector<char> structural;
    if (P.ef_uni && P.ge_kw > 0) {
      structural.assign(n, 0);
      vector<char> rmark(L, 0);
      for (long i = 0; i < L; ++i) rmark[i] = (hs[i] != syn[i]);
      // After a check block (the fallback's second kind of message, end of run_trial): a row of the block that
      // is unsatisfied holds a wrong element, so its light elements are candidates like those next to any
      // other unsatisfied row. Only the newest block marks candidates (the older ones are smaller and would
      // mark more elements); "light" then goes by the weight in the first message, since every element has
      // one more row per block; and the second level does not spread through block rows.
      const bool has_chk = !chk_blocks.empty();
      vector<char> chkrow;
      if (has_chk) {
        chkrow.assign(L, 0);
        for (size_t b = 0; b < chk_blocks.size(); ++b)
          for (long i = chk_blocks[b].first; i < chk_blocks[b].second; ++i) {
            chkrow[i] = 1;
            if (b + 1 < chk_blocks.size()) rmark[i] = 0;
          }
      }
      const int levels = (R.unsat <= P.ge_s2) ? 2 : 1;
      for (int lev = 0; lev < levels; ++lev) {
        vector<int> add;
        for (long j = 0; j < n; ++j) {
          const long wtj = has_chk ? (long)deg0[j] : G.voff[j + 1] - G.voff[j];
          if (structural[j] || wtj > P.ge_kw) continue;
          bool hit = false;
          for (long e = G.voff[j]; e < G.voff[j + 1] && !hit; ++e) hit = rmark[G.vrow[e]];
          if (hit) { structural[j] = 1; add.push_back((int)j); }
        }
        for (int j : add)
          for (long e = G.voff[j]; e < G.voff[j + 1]; ++e)
            if (!has_chk || !chkrow[G.vrow[e]]) rmark[G.vrow[e]] = 1;
      }
    }
    // is element j unknown in the set (fam, w, T)?
    auto inU = [&](long j, int fam, int w, float T) -> bool {
      const long wt = G.voff[j + 1] - G.voff[j];
      if (fam == 2) return fabsf(totv[j]) < T || (!structural.empty() && structural[j]);
      if (fam == 0) return wt <= w || (T > 0 && fabsf(totv[j]) < T);
      return (wt <= w && totv[j] < T) || fabsf(totv[j]) < 8;
    };
    // bookkeeping that lets the ladder skip sets (families 0 and 1 only)
    vector<pair<int, float>> closedA;  // family 1: the closed sets of family 0
    int loose = 0;   // sets that left too much freedom for a full list; after 8 the ladder stops
    vector<array<double, 3>> seen;     // (w, T, unknowns) of the sets that were looked at
    vector<pair<int, float>> closed;   // sets that cannot contain the answer; smaller ones are skipped
    // scratch for peeling on the whole matrix, per row: unknowns left (rdeg), XOR of their element numbers
    // (rx: with one unknown left, that is the element), parity still to be explained (res); per element:
    // still unknown (alive). rid maps a row to its index in the core.
    vector<int> rdeg(L), rx(L);
    vector<char> res(L), alive(n);
    vector<int> rid(L, -1);
    // `wrong` is kept up to date by toggle (flip a list of elements), so a candidate is tested in O(its size)
    long wrong = count_wrong();
    // The 64-bit check is a XOR of one hash per element (chk). rest_now: Alice's check (her elements are
    // j >= d) against the check of Bob's current answer (the elements he keeps, hard == 0). That is the XOR
    // over exactly the elements he still has wrong, whichever they are. With closed chains switched on, restv
    // holds that value and toggle keeps it up to date (rest_live).
    auto chk = [&](long j) { u64 x = (seed ^ 0x3c6ef372fe94f82bULL) + (u64)j * 0x9E3779B97F4A7C15ULL; return sm64(x); };
    auto rest_now = [&]() {
      u64 r = 0;
      for (long j = 0; j < n; ++j) if ((j >= d) != (hard[j] == 0)) r ^= chk(j);
      return r;
    };
    u64 restv = 0;
    bool rest_live = false;
    auto toggle = [&](const vector<int> &c) {
      for (int v : c) {
        wrong += (hard[v] == (char)(v < d)) ? 1 : -1;
        hard[v] ^= 1;
        if (rest_live) restv ^= chk(v);
      }
    };
    bool solved = false;
    double last2 = -1;   // size of the last family-2 set that was looked at
    Rng sr{seed ^ 0x7f4a7c15ULL};   // random column orders (same stream as ge_finish)
    // Closed chains (ef_cw=1; NOTES_ERASURE.md section 10). Two or three elements with two rows each whose
    // rows cancel (twins on the same pair of rows, triangles) can be flipped together without disturbing any
    // row, and BP is often sure of the wrong side of one, so no unknown set contains it. They are few. All of
    // them are listed once, each under the XOR of its members' hashes; an answer that is "this candidate plus
    // one closed chain" is then a single lookup of what is left of the check. The listing is skipped when the
    // two-row elements are too dense for it (sum of squared row loads above 2e8).
    unordered_map<u64, array<int, 3>> chains;
    bool chains_built = false;
    auto build_chains = [&]() {
      chains_built = true;
      vector<int> ea, eb, ev;   // a two-row element as an edge between its rows (ea < eb), and its number
      for (long j = 0; j < n; ++j)
        if (G.voff[j + 1] - G.voff[j] == 2) {
          int a = G.vrow[G.voff[j]], b = G.vrow[G.voff[j] + 1];
          if (a > b) swap(a, b);
          ea.push_back(a); eb.push_back(b); ev.push_back((int)j);
        }
      const long m = (long)ev.size();
      vector<long> off(L + 1, 0);
      for (long e = 0; e < m; ++e) { off[ea[e] + 1]++; off[eb[e] + 1]++; }
      double work = 0;
      for (long i = 0; i < L; ++i) { work += (double)off[i + 1] * (double)off[i + 1]; off[i + 1] += off[i]; }
      if (work > 2e8) return;
      vector<pair<int, int>> adj(2 * m);   // per row: (the other row, the element), sorted
      {
        vector<long> pos(off.begin(), off.end() - 1);
        for (long e = 0; e < m; ++e) { adj[pos[ea[e]]++] = {eb[e], ev[e]}; adj[pos[eb[e]]++] = {ea[e], ev[e]}; }
      }
      for (long i = 0; i < L; ++i) sort(adj.begin() + off[i], adj.begin() + off[i + 1]);
      unordered_multimap<u64, int> edge;   // (lower row, higher row) -> element: the third side of a triangle
      edge.reserve((size_t)m * 2);
      for (long e = 0; e < m; ++e) edge.emplace(((u64)ea[e] << 32) | (u64)(unsigned)eb[e], ev[e]);
      for (long a = 0; a < L; ++a)       // every chain once, from its lowest row a
        for (long x = off[a]; x < off[a + 1]; ++x) {
          const int b = adj[x].first, e1 = adj[x].second;
          if (b < a) continue;
          for (long y = x + 1; y < off[a + 1]; ++y) {
            const int c = adj[y].first, e2 = adj[y].second;
            if (c == b) { chains.emplace(chk(e1) ^ chk(e2), array<int, 3>{e1, e2, -1}); continue; }   // twins
            auto range = edge.equal_range(((u64)b << 32) | (u64)(unsigned)c);                          // triangle a < b < c
            for (auto it = range.first; it != range.second; ++it)
              chains.emplace(chk(e1) ^ chk(e2) ^ chk(it->second), array<int, 3>{e1, e2, it->second});
          }
        }
    };
    // Is the answer the current decision plus one closed chain? If so, flip the chain and return true.
    auto chain_lookup = [&]() -> bool {
      if (!chains_built) { build_chains(); restv = rest_now(); rest_live = true; }
      if (chains.empty()) return false;
      auto it = chains.find(restv);
      if (it == chains.end()) return false;
      vector<int> c;
      for (int v : it->second) if (v >= 0) c.push_back(v);
      toggle(c);
      if (wrong == 0) { R.ef_chain = true; return true; }
      toggle(c);
      return false;
    };
    // The test of a candidate: set size and check agree (wrong == 0), or, with ef_cw, they do after one closed
    // chain is flipped as well.
    auto accept = [&]() -> bool { return wrong == 0 || (P.ef_cw && chain_lookup()); };
    // One unknown set (fam, w, T): peel, inactivate, solve, list. Returns true when it gave the answer, and then
    // leaves hard/hs exact.
    auto try_set = [&](int fam, int w, float T) -> bool {
        // ---- skip sets that cannot help: duplicates of "every column", sets ruled out by a larger closed set,
        //      sets with far more unknowns than rows, and sets equal to one already looked at
        if (fam == 0 && w == wmax && T != 0) return false;   // every column is unknown already
        if (fam == 0 && w == 0 && T == 0) return false;
        bool skip = false;
        if (fam == 1) for (auto &c : closedA) if (w <= c.first && 8 <= c.second) skip = true;
        if (fam != 2) for (auto &c : closed) if (w <= c.first && T <= c.second) skip = true;
        if (skip || (fam != 2 && loose >= 8)) return false;
        // more unknowns than rows by a margin: the freedom left is far beyond any list
        long cnt = 0;
        for (long j = 0; j < n; ++j) cnt += inU(j, fam, w, T);
        if (cnt > L + P.ef_free + P.ef_dense + 64) return false;   // (64: slack for rows that are redundant)
        if (fam == 2) { if ((double)cnt == last2) return false; last2 = (double)cnt; }
        // the same set as a larger class that was looked at already
        if (fam != 2) {
          for (auto &c : seen) if (w <= c[0] && T <= c[1] && (double)cnt == c[2]) skip = true;
          if (skip) return false;
          seen.push_back({(double)w, (double)T, (double)cnt});
        }
        ++R.ef_tries;
        // ---- peeling on the whole matrix (one bit per row)
        // The unknowns are "flip this element or not" relative to BP's decision, so the right-hand side of a
        // row is whether it is unsatisfied now (res). A row with one unknown left fixes it: flip it when the
        // row's remaining parity is 1 (those elements go to `forced`). A row with no unknown left and parity 1
        // is a contradiction: no answer has all its wrong elements inside U.
        fill(rdeg.begin(), rdeg.end(), 0);
        fill(rx.begin(), rx.end(), 0);
        long nU = 0;
        for (long j = 0; j < n; ++j) {
          const bool in = inU(j, fam, w, T);
          alive[j] = in;
          if (!in) continue;
          ++nU;
          for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) { rdeg[G.vrow[e]]++; rx[G.vrow[e]] ^= (int)j; }
        }
        vector<int> st, forced;
        for (long i = 0; i < L; ++i) { res[i] = (hs[i] != syn[i]); if (rdeg[i] == 1) st.push_back((int)i); }
        while (!st.empty()) {
          const int r = st.back(); st.pop_back();
          if (rdeg[r] != 1) continue;
          const int j = rx[r];
          const char ej = res[r];
          alive[j] = 0;
          for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) {
            const int q = G.vrow[e];
            rdeg[q]--; rx[q] ^= j;
            if (ej) res[q] ^= 1;
            if (rdeg[q] == 1) st.push_back(q);
          }
          if (ej) forced.push_back(j);
        }
        bool consistent = true;
        for (long i = 0; i < L && consistent; ++i) if (rdeg[i] == 0 && res[i]) consistent = false;
        vector<int> cols;   // the core: unknowns that peeling did not fix (core column c is element cols[c])
        if (consistent) for (long j = 0; j < n; ++j) if (alive[j]) cols.push_back((int)j);
        const int nc = (int)cols.size();
        long dim = -1, tried = 0;   // free columns of the dense system; candidates tested
        int nr = 0, I = 0;          // rows of the core; inactivated columns
        bool found = false, exhaustive = false, toobig = false;   // exhaustive: every candidate was listed
        if (consistent) {
          // ---- the core in compact form: core columns 0..nc-1, core rows 0..nr-1 (rows[i] is the row of M),
          //      edges by column (coffc/crow) and by row (roff/rcol)
          vector<int> rows, crow;
          vector<long> coffc(nc + 1, 0);
          for (int c = 0; c < nc; ++c) {
            for (long e = G.voff[cols[c]]; e < G.voff[cols[c] + 1]; ++e) {
              const int r = G.vrow[e];
              if (rid[r] < 0) { rid[r] = (int)rows.size(); rows.push_back(r); }
              crow.push_back(rid[r]);
            }
            coffc[c + 1] = (long)crow.size();
          }
          nr = (int)rows.size();
          for (int r : rows) rid[r] = -1;
          vector<long> roff(nr + 1, 0);
          for (int x : crow) roff[x + 1]++;
          for (int i = 0; i < nr; ++i) roff[i + 1] += roff[i];
          vector<int> rcol(crow.size());
          {
            vector<long> pos(roff.begin(), roff.end() - 1);
            for (int c = 0; c < nc; ++c) for (long a = coffc[c]; a < coffc[c + 1]; ++a) rcol[pos[crow[a]]++] = c;
          }
          // ---- pass 1: the order of peeling and inactivation (no arithmetic yet)
          // Always take a row with the fewest open columns: with one, peel that column (it is fixed by the row);
          // with more, inactivate one of them and go on. ops records the order: {row, column} for a peeled
          // column, {-1, column} for an inactivated one. Rows are kept in buckets by open-column count
          // (deg, capped at DEG_CAP; rxc = XOR of the open columns, which is the column when only one is left).
          vector<int> deg(nr, 0), rxc(nr, 0);
          for (int c = 0; c < nc; ++c) for (long a = coffc[c]; a < coffc[c + 1]; ++a) { deg[crow[a]]++; rxc[crow[a]] ^= c; }
          const int DEG_CAP = 16;
          vector<vector<int>> bucket(DEG_CAP + 1);
          for (int i = 0; i < nr; ++i) bucket[min(deg[i], DEG_CAP)].push_back(i);
          vector<char> state(nc, 0), used(nr, 0);   // state: 0 open, 1 peeled, 2 inactivated; used: row peeled a column
          vector<int> rowof(nc, -1), inact;         // the row that peeled a column; the inactivated columns in order
          vector<pair<int, int>> ops;
          ops.reserve(nc);
          int cur = 1;
          long remaining = nc;
          while (remaining > 0) {
            while (cur <= DEG_CAP && bucket[cur].empty()) ++cur;
            if (cur > DEG_CAP) break;
            const int r = bucket[cur].back(); bucket[cur].pop_back();
            const int dg = deg[r];
            if (dg < 1 || min(dg, DEG_CAP) != cur) continue;   // stale entry
            int j = -1;
            if (dg == 1) { j = rxc[r]; state[j] = 1; rowof[j] = r; used[r] = 1; ops.push_back({r, j}); }
            else {
              // which column of the row is set aside: the heaviest; as the only finishing step (ef_uni) the
              // most reliable one, so that the columns that end up free are the ones BP is surest of
              long bw = -1;
              float br = -1;
              for (long a = roff[r]; a < roff[r + 1]; ++a) {
                const int c = rcol[a];
                if (state[c] != 0) continue;
                const long wt = coffc[c + 1] - coffc[c];
                const float rl = P.ef_uni ? fabsf(totv[cols[c]]) : 0.f;
                if (rl > br || (rl == br && wt > bw)) { br = rl; bw = wt; j = c; }
              }
              state[j] = 2; inact.push_back(j); ops.push_back({-1, j});
            }
            --remaining;
            if ((int)inact.size() > P.ef_imax) break;
            for (long a = coffc[j]; a < coffc[j + 1]; ++a) {
              const int q = crow[a];
              deg[q]--; rxc[q] ^= j;
              if (deg[q] >= 1 && (deg[q] < DEG_CAP || q == r)) {
                const int k = min(deg[q], DEG_CAP);
                bucket[k].push_back(q);
                if (k < cur) cur = k;
              }
            }
          }
          I = (int)inact.size();
          const int Wb = (I + 1 + 63) / 64;   // 64-bit words per row expression
          toobig = (I > P.ef_imax) || ((double)nr * Wb * 8.0 > P.ef_mem * 1e6);
          if (!toobig) {
            // ---- pass 2: the same order with row expressions (bits 0..I-1: inactivated columns, bit I: constant)
            // X[i] is what row i still requires, as an affine function of the inactivated columns. Inactivating
            // column t adds symbol t to its rows; peeling column j by row r makes j equal to X[r], which is
            // then added into j's other rows. Afterwards a peeled column c equals X[rowof[c]].
            const int kw = I >> 6;
            const u64 kb = (u64)1 << (I & 63);
            vector<u64> X((size_t)nr * Wb, 0);
            for (int i = 0; i < nr; ++i) if (res[rows[i]]) X[(size_t)i * Wb + kw] |= kb;
            int t = 0;
            for (auto &op : ops) {
              const int j = op.second;
              if (op.first < 0) {
                for (long a = coffc[j]; a < coffc[j + 1]; ++a) X[(size_t)crow[a] * Wb + (t >> 6)] ^= (u64)1 << (t & 63);
                ++t;
              } else {
                const int r = op.first;
                const u64 *pr = &X[(size_t)r * Wb];
                const int hi = min(Wb - 1, t >> 6);   // inactivated columns so far live in words 0..hi
                for (long a = coffc[j]; a < coffc[j + 1]; ++a) {
                  const int q = crow[a];
                  if (q == r) continue;
                  u64 *xq = &X[(size_t)q * Wb];
                  for (int x = 0; x <= hi; ++x) xq[x] ^= pr[x];
                  if (kw > hi) xq[kw] ^= pr[kw];
                }
              }
            }
            // ---- the left-over rows: a dense system in the inactivated columns
            // Dsys: ne equations (rows that peeled nothing and are not trivially 0 = 0), I unknowns, the
            // constant in bit I. Dsys0 keeps a copy for the random re-orderings of the ef_uni count below
            // (only when I <= 3000, to bound time and memory).
            vector<int> eq;
            for (int i = 0; i < nr; ++i) {
              if (used[i]) continue;
              const u64 *xi = &X[(size_t)i * Wb];
              bool nz = false;
              for (int x = 0; x < Wb && !nz; ++x) nz = (xi[x] != 0);
              if (nz) eq.push_back(i);
            }
            const int ne = (int)eq.size();
            vector<u64> Dsys((size_t)ne * Wb);
            for (int i = 0; i < ne; ++i) memcpy(&Dsys[(size_t)i * Wb], &X[(size_t)eq[i] * Wb], (size_t)Wb * 8);
            vector<u64> Dsys0;
            if (P.ef_uni && I <= 3000) Dsys0 = Dsys;
            // Gauss-Jordan with pivots taken least reliable first (perm), so the columns left free (no pivot)
            // are the ones BP is surest of: the answer then rarely needs many of them flipped.
            vector<int> perm(I);
            for (int i = 0; i < I; ++i) perm[i] = i;
            sort(perm.begin(), perm.end(), [&](int a, int b) {
              const float fa = fabsf(totv[cols[inact[a]]]), fb = fabsf(totv[cols[inact[b]]]);
              return fa < fb || (fa == fb && a < b);
            });
            vector<int> pivcol;
            vector<char> isfree(I, 1);
            int rank = 0;
            for (int pi = 0; pi < I && rank < ne; ++pi) {
              const int c = perm[pi], cw = c >> 6;
              const u64 cb = (u64)1 << (c & 63);
              int p = -1;
              for (int i = rank; i < ne; ++i) if (Dsys[(size_t)i * Wb + cw] & cb) { p = i; break; }
              if (p < 0) continue;
              if (p != rank) for (int x = 0; x < Wb; ++x) swap(Dsys[(size_t)p * Wb + x], Dsys[(size_t)rank * Wb + x]);
              const u64 *pr = &Dsys[(size_t)rank * Wb];
              for (int i = 0; i < ne; ++i)
                if (i != rank && (Dsys[(size_t)i * Wb + cw] & cb)) {
                  u64 *q = &Dsys[(size_t)i * Wb];
                  for (int x = 0; x < Wb; ++x) q[x] ^= pr[x];
                }
              isfree[c] = 0;
              pivcol.push_back(c);
              ++rank;
            }
            for (int i = rank; i < ne && consistent; ++i) if (Dsys[(size_t)i * Wb + kw] & kb) consistent = false;
            if (consistent) {
              dim = I - rank;
              // a solution of the dense system as a bit vector z; the flips it implies in the core
              auto expand = [&](const vector<u64> &z) {
                vector<int> sup;
                for (int x = 0; x < I; ++x) if ((z[x >> 6] >> (x & 63)) & 1) sup.push_back(cols[inact[x]]);
                for (int c = 0; c < nc; ++c) {
                  if (state[c] != 1) continue;
                  const u64 *xr = &X[(size_t)rowof[c] * Wb];
                  u64 acc = 0;
                  for (int x = 0; x < Wb; ++x) acc ^= xr[x] & z[x];
                  if (__builtin_popcountll(acc) & 1) sup.push_back(cols[c]);
                }
                return sup;
              };
              // part = the particular solution (all free columns 0) as a list of elements to flip, including
              // the elements fixed by the first peeling
              vector<u64> z(Wb, 0);
              z[kw] |= kb;   // the constant
              for (int i = 0; i < rank; ++i) if (Dsys[(size_t)i * Wb + kw] & kb) z[pivcol[i] >> 6] |= (u64)1 << (pivcol[i] & 63);
              vector<int> part = expand(z);
              part.insert(part.end(), forced.begin(), forced.end());
              vector<int> fr;   // free columns, least reliable first
              for (int pi = 0; pi < I; ++pi) if (isfree[perm[pi]]) fr.push_back(perm[pi]);
              // kvec(c): the elements that change together when free column c is flipped (one basis vector of
              // the solution space; flipping it keeps every row satisfied)
              auto kvec = [&](int c) {
                fill(z.begin(), z.end(), 0);
                z[c >> 6] |= (u64)1 << (c & 63);
                for (int i = 0; i < rank; ++i) if (Dsys[(size_t)i * Wb + (c >> 6)] & ((u64)1 << (c & 63))) z[pivcol[i] >> 6] |= (u64)1 << (pivcol[i] & 63);
                return expand(z);
              };
              // ---- dense rows (ef_dense = r > 0): r more rows of the sketch in which every element takes part
              // with probability 1/2. Each one removes one free column, so up to r + ef_free of them are settled
              // without a list: the r rows are a linear system in the coefficients of the basis vectors.
              // dw(j) gives element j's bits in the r dense rows (a hash; bits 0..63 in a, 64..127 in b). Their
              // syndrome against the truth is t0/t1 (the XOR over the wrong elements: what is left to explain).
              // V: one equation per dense row, one unknown per basis vector kall[k], constant in column nd.
              // Its solution space (base + nul) is listed with a Gray code as below. This path is used where
              // half of B is different (ef=3 ef_dense=64); the regression covers it.
              bool dense_done = false;
              if (P.ef_dense > 0 && dim > 0 && dim <= P.ef_dense + P.ef_free) {
                dense_done = true;
                const int r = P.ef_dense;
                auto dw = [&](long j, u64 &a, u64 &b) {
                  u64 x = (seed ^ 0x6a09e667f3bcc909ULL) + (u64)j * 0x9E3779B97F4A7C15ULL;
                  a = sm64(x); b = sm64(x);
                  if (r < 64) { a &= ((u64)1 << r) - 1; b = 0; }
                  else if (r < 128) b &= ((u64)1 << (r - 64)) - 1;
                };
                vector<vector<int>> kall;
                for (int i = 0; i < (int)dim; ++i) kall.push_back(kvec(fr[i]));
                toggle(part);
                tried = 1;
                found = (wrong == 0);
                exhaustive = true;
                if (!found) {
                  u64 t0 = 0, t1 = 0, a, b;
                  for (long j = 0; j < n; ++j) if (hard[j] != (char)(j < d)) { dw(j, a, b); t0 ^= a; t1 ^= b; }
                  const int nd = (int)dim, Wd = (nd + 1 + 63) / 64;
                  vector<u64> V((size_t)r * Wd, 0);
                  for (int k = 0; k <= nd; ++k) {
                    u64 v0 = t0, v1 = t1;
                    if (k < nd) { v0 = 0; v1 = 0; for (int v : kall[k]) { dw(v, a, b); v0 ^= a; v1 ^= b; } }
                    for (int bit = 0; bit < r && bit < 128; ++bit)
                      if (((bit < 64 ? v0 >> bit : v1 >> (bit - 64)) & 1)) V[(size_t)bit * Wd + (k >> 6)] |= (u64)1 << (k & 63);
                  }
                  vector<int> pc;
                  vector<char> fre(nd, 1);
                  int rk = 0;
                  for (int c = 0; c < nd && rk < r; ++c) {
                    const int cw = c >> 6;
                    const u64 cb = (u64)1 << (c & 63);
                    int p = -1;
                    for (int i = rk; i < r; ++i) if (V[(size_t)i * Wd + cw] & cb) { p = i; break; }
                    if (p < 0) continue;
                    if (p != rk) for (int x = 0; x < Wd; ++x) swap(V[(size_t)p * Wd + x], V[(size_t)rk * Wd + x]);
                    for (int i = 0; i < r; ++i)
                      if (i != rk && (V[(size_t)i * Wd + cw] & cb)) for (int x = 0; x < Wd; ++x) V[(size_t)i * Wd + x] ^= V[(size_t)rk * Wd + x];
                    fre[c] = 0; pc.push_back(c); ++rk;
                  }
                  const u64 hb = (u64)1 << (nd & 63);
                  bool cons = true;
                  for (int i = rk; i < r && cons; ++i) if (V[(size_t)i * Wd + (nd >> 6)] & hb) cons = false;
                  if (cons) {
                    vector<int> base;
                    for (int i = 0; i < rk; ++i) if (V[(size_t)i * Wd + (nd >> 6)] & hb) base.push_back(pc[i]);
                    vector<vector<int>> nul;
                    for (int c = 0; c < nd; ++c) {
                      if (!fre[c]) continue;
                      vector<int> nv{c};
                      for (int i = 0; i < rk; ++i) if (V[(size_t)i * Wd + (c >> 6)] & ((u64)1 << (c & 63))) nv.push_back(pc[i]);
                      nul.push_back(nv);
                    }
                    const int m = (int)nul.size();
                    vector<vector<int>> comp(m);   // each open combination as one list of columns
                    double work = 0;
                    for (int q = 0; q < m && m <= P.ef_free; ++q) {
                      vector<int> all;
                      for (int k : nul[q]) all.insert(all.end(), kall[k].begin(), kall[k].end());
                      sort(all.begin(), all.end());
                      for (size_t x = 0; x < all.size();) {
                        size_t y = x;
                        while (y < all.size() && all[y] == all[x]) ++y;
                        if ((y - x) & 1) comp[q].push_back(all[x]);
                        x = y;
                      }
                      work += (double)comp[q].size();
                    }
                    exhaustive = (m <= P.ef_free) && (m == 0 || work / m * pow(2.0, (double)m) <= 2.7e8);
                    if (exhaustive) {
                      for (int k : base) toggle(kall[k]);
                      ++tried;
                      found = (wrong == 0);
                      u64 gray = 0;
                      for (u64 i = 1; !found && i < (1ULL << m); ++i) {
                        const int bb = __builtin_ctzll(i);
                        toggle(comp[bb]);
                        gray ^= (1ULL << bb);
                        ++tried;
                        found = (wrong == 0);
                      }
                      if (!found) {
                        for (int bb = 0; bb < m; ++bb) if ((gray >> bb) & 1) toggle(comp[bb]);
                        for (int k : base) toggle(kall[k]);
                      }
                    }
                  }
                }
                if (!found) toggle(part);
              }
              if (!dense_done) {
              // ---- the list (the usual path): the particular solution, then every combination of the first
              // kd free columns (least reliable first) by Gray code, each tested by set size and check.
              // ker[i] = kvec(fr[i]). kd is limited by ef_free and by the work bound below.
              vector<vector<int>> ker;
              double work = 0;
              const int klist = (dim <= P.ef_free + 16) ? P.ef_free : 0;   // far too much freedom: no partial list
              for (int i = 0; i < (int)fr.size() && i < klist; ++i) { ker.push_back(kvec(fr[i])); work += (double)ker.back().size(); }
              // work bound: (average flips per basis vector) * 2^kd element flips at most 2.7e8, about 2^28
              while (!ker.empty() && work / (double)ker.size() * pow(2.0, (double)ker.size()) > 2.7e8) { work -= (double)ker.back().size(); ker.pop_back(); }
              const int kd = (int)ker.size();
              exhaustive = (kd == dim);
              toggle(part);
              tried = 1;
              found = accept();
              if (!exhaustive) ++loose;
              if (!found && !exhaustive) {
                // too much freedom for a full list: first the free columns one at a time, least reliable first
                // (at most ef_o1 of them, and a work budget xw of 4e9 word operations for computing kvec)
                double xw = 0;
                for (int i = 0; i < (int)fr.size() && i < P.ef_o1 && !found && xw < 4e9; ++i) {
                  const vector<int> kv = (i < kd) ? ker[i] : kvec(fr[i]);
                  toggle(kv);
                  ++tried;
                  found = accept();
                  if (!found) toggle(kv);
                  xw += (double)nc * Wb;
                }
              }
              u64 gray = 0;
              for (u64 i = 1; !found && i < (1ULL << kd); ++i) {
                const int b = __builtin_ctzll(i);
                toggle(ker[b]);
                gray ^= (1ULL << b);
                ++tried;
                found = accept();
              }
              if (!found) {
                for (int b = 0; b < kd; ++b) if ((gray >> b) & 1) toggle(ker[b]);
                toggle(part);
              }
              }
              if (!found && !exhaustive && P.ef_uni) {
                // ---- the short list (ef_uni only; NOTES_ERASURE.md section 7, item 3, and section 9)
                // Too much freedom for a full list. Answers that flip at most one free column, two (when at
                // most ge_o2 are free) or three (at most ge_o3) are still found, and without trying them one
                // by one, because the 64-bit check is a XOR of per-element hashes (chk). The elements a
                // candidate flips have to XOR to `rest`: Alice's check against the check of Bob's current
                // answer. Every free column has one hash (hf: the XOR over everything that flips with it), so
                // a single flip is one lookup of the target, a pair one lookup per free column, a triple one
                // per pair of free columns. A hit is expanded and tested like any other candidate.
                // Further information sets: the dense system again with a random column order (up to ge_sets
                // in all), which changes which columns are free.
                const u64 rest = rest_now();
                // Q[t]: XOR of the hashes of everything that flips with inactivated column t (t = I: the constant)
                vector<u64> Q((size_t)Wb * 64, 0);
                for (int x = 0; x < I; ++x) Q[x] = chk(cols[inact[x]]);
                for (int c = 0; c < nc; ++c) {
                  if (state[c] != 1) continue;
                  const u64 g = chk(cols[c]);
                  const u64 *xr = &X[(size_t)rowof[c] * Wb];
                  for (int wd = 0; wd < Wb; ++wd)
                    for (u64 b = xr[wd]; b; b &= b - 1) Q[(size_t)wd * 64 + __builtin_ctzll(b)] ^= g;
                }
                u64 gforced = 0;
                for (int v : forced) gforced ^= chk(v);
                // One information set. Mr: the dense system fully reduced; row i has its pivot in column pc[i];
                // isf marks the free columns. Returns true when it found the answer (hard is then exact).
                auto short_list = [&](const vector<u64> &Mr, const vector<int> &pc, const vector<char> &isf) -> bool {
                  const int rk = (int)pc.size();
                  u64 tgt = rest ^ gforced ^ Q[I];   // what is left to explain after the particular solution
                  for (int i = 0; i < rk; ++i) if (Mr[(size_t)i * Wb + kw] & kb) tgt ^= Q[pc[i]];
                  vector<int> fc, fidx(I, -1);
                  for (int x = 0; x < I; ++x) if (isf[x]) { fidx[x] = (int)fc.size(); fc.push_back(x); }
                  const int nfree = (int)fc.size();
                  vector<u64> hf(nfree);
                  for (int a = 0; a < nfree; ++a) hf[a] = Q[fc[a]];
                  for (int i = 0; i < rk; ++i) {
                    const u64 *row = &Mr[(size_t)i * Wb];
                    const u64 qp = Q[pc[i]];
                    for (int wd = 0; wd < Wb; ++wd)
                      for (u64 b = row[wd]; b; b &= b - 1) {
                        const int t = wd * 64 + __builtin_ctzll(b);
                        if (t < I && fidx[t] >= 0) hf[fidx[t]] ^= qp;
                      }
                  }
                  unordered_map<u64, int> at;
                  at.reserve((size_t)nfree * 2);
                  for (int a = 0; a < nfree; ++a) at.emplace(hf[a], a);
                  vector<int> S;   // the free columns the answer flips
                  bool hit = (tgt == 0);
                  if (!hit) { auto it = at.find(tgt); if (it != at.end()) { S = {it->second}; hit = true; } }
                  if (!hit && nfree <= P.ge_o2)
                    for (int a = 0; a < nfree && !hit; ++a) {
                      auto it = at.find(tgt ^ hf[a]);
                      if (it != at.end() && it->second != a) { S = {a, it->second}; hit = true; }
                    }
                  if (!hit && nfree <= P.ge_o3)
                    for (int a = 0; a < nfree && !hit; ++a)
                      for (int b = a + 1; b < nfree && !hit; ++b) {
                        auto it = at.find(tgt ^ hf[a] ^ hf[b]);
                        if (it != at.end() && it->second != a && it->second != b) { S = {a, b, it->second}; hit = true; }
                      }
                  if (!hit) return false;
                  // the candidate as a solution of the dense system, expanded to the elements it flips
                  vector<u64> zc(Wb, 0);
                  zc[kw] |= kb;
                  auto flipbit = [&](int c) { zc[c >> 6] ^= (u64)1 << (c & 63); };
                  for (int i = 0; i < rk; ++i) if (Mr[(size_t)i * Wb + kw] & kb) flipbit(pc[i]);
                  for (int a : S) {
                    const int c = fc[a];
                    flipbit(c);
                    for (int i = 0; i < rk; ++i) if (Mr[(size_t)i * Wb + (c >> 6)] & ((u64)1 << (c & 63))) flipbit(pc[i]);
                  }
                  vector<int> fl = expand(zc);
                  fl.insert(fl.end(), forced.begin(), forced.end());
                  toggle(fl);
                  if (wrong == 0) return true;
                  toggle(fl);
                  return false;
                };
                // Simulator self-check (not part of the decoder): what the true answer says the short list
                // should find in an information set. A disagreement is counted and reported by main.
                long outside = 0;
                for (long j = 0; j < n; ++j) outside += (hard[j] != (char)(j < d)) && !inU(j, fam, w, T);
                auto truth_says = [&](const vector<char> &isf) {
                  if (outside) return false;
                  int o = 0;
                  for (int x = 0; x < I; ++x) if (isf[x]) { const int v = cols[inact[x]]; o += (hard[v] != (char)(v < d)); }
                  return o <= 1 || (o == 2 && dim <= P.ge_o2) || (o == 3 && dim <= P.ge_o3);
                };
                ++g_list_calls;
                {
                  const bool want = truth_says(isfree);
                  found = short_list(Dsys, pivcol, isfree);
                  if (want != found) ++g_list_mism;
                }
                for (int s2 = 1; s2 < P.ge_sets && !found && !Dsys0.empty(); ++s2) {
                  vector<u64> Mx = Dsys0;
                  vector<int> pm(I);
                  for (int x = 0; x < I; ++x) pm[x] = x;
                  for (int x = I - 1; x > 0; --x) swap(pm[x], pm[(int)sr.below((u64)x + 1)]);
                  vector<char> isf(I, 1);
                  vector<int> pc2;
                  int rk = 0;
                  for (int pi = 0; pi < I && rk < ne; ++pi) {
                    const int c = pm[pi], cw = c >> 6;
                    const u64 cb = (u64)1 << (c & 63);
                    int p = -1;
                    for (int i = rk; i < ne; ++i) if (Mx[(size_t)i * Wb + cw] & cb) { p = i; break; }
                    if (p < 0) continue;
                    if (p != rk) for (int x = 0; x < Wb; ++x) swap(Mx[(size_t)p * Wb + x], Mx[(size_t)rk * Wb + x]);
                    for (int i = 0; i < ne; ++i)
                      if (i != rk && (Mx[(size_t)i * Wb + cw] & cb)) for (int x = 0; x < Wb; ++x) Mx[(size_t)i * Wb + x] ^= Mx[(size_t)rk * Wb + x];
                    isf[c] = 0;
                    pc2.push_back(c);
                    ++rk;
                  }
                  ++tried;
                  const bool want = truth_says(isf);
                  found = short_list(Mx, pc2, isf);
                  if (want != found) ++g_list_mism;
                }
                if (found) ++g_list_hits;
              }
            }
          }
        }
        if (P.verbose >= 1)
          fprintf(stderr, "  ef %c w<=%d T=%g: unknowns %ld, forced by peeling %zu, core %d columns x %d rows, inactivated %d, %s, free %ld, candidates %ld -> %s\n",
                  fam == 0 ? 'A' : (fam == 1 ? 'B' : 'C'), w, T, nU, forced.size(), nc, nr, I, consistent ? "consistent" : "contradiction", dim, tried,
                  found ? "solved" : (toobig ? "too big" : "no"));
        if (found) {
          R.ef_w = w; R.ef_T = T; R.ef_core = nc; R.ef_dim = dim; R.ef_forced = (long)forced.size(); R.ef_L = nU; R.ef_inact = I;
          R.fin_list = max(R.fin_list, tried);
          for (long i = 0; i < L; ++i) hs[i] = syn[i];
          R.unsat = 0;
          return true;
        }
        if (fam != 2 && (!consistent || (!toobig && exhaustive))) closed.push_back({w, T});
        return false;
    };
    // ---- the ladder of unknown sets
    if (P.ef_uni) {
      // the only finishing step: every column; then the uncertain columns with the light columns next to the
      // unsatisfied rows, smallest set first (cheap, and what a stalled BP run needs); then the weight classes.
      // With ef_cw, before all that: every row holds and the set is wrong, so it may be one closed chain away.
      if (P.ef_cw && R.unsat == 0) solved = chain_lookup();
      if (!solved && wmax <= P.ef_w) solved = try_set(0, wmax, 0);
      for (float T : {5.f, 8.f, 11.f, 14.f, 17.f, 20.f, 24.f}) if (!solved) solved = try_set(2, 0, T);
      for (int w : clsA) {
        if (w == wmax || w > P.ef_w) continue;
        for (float T : TsA) if (!solved) solved = try_set(0, w, T);
      }
    } else {   // the earlier form of the step (comparison only): family 0, then family 1 if ef_fam=1
      for (int fam = 0; fam <= P.ef_fam && !solved; ++fam) {
        if (fam == 1) { closedA = closed; closed.clear(); seen.clear(); loose = 0; }
        for (int w : (fam == 0 ? clsA : clsB)) {
          if (w > P.ef_w) continue;
          for (float T : (fam == 0 ? TsA : TsB)) if (!solved) solved = try_set(fam, w, T);
        }
      }
    }
    R.ef_secs += chrono::duration<double>(chrono::steady_clock::now() - tef0).count();
    return solved;
  };
  // ============================================================================ evaluation
  // Diagnosis only (verbose >= 1): describe the wrong set of a failed run, split into connected pieces (two
  // wrong elements are connected when they share a row), with each member's weight, LLR and decision.
  auto diag_wrong = [&]() {
    vector<int> E;
    for (long j = 0; j < n; ++j) if (hard[j] != (j < d)) E.push_back((int)j);
    long ones = 0;
    for (long j = 0; j < n; ++j) ones += hard[j];
    fprintf(stderr, "  FAILED: unsat %ld wrong %zu, decided ones %ld (truth %ld)\n", R.unsat, E.size(), ones, d);
    if (E.size() > 400) return;
    unordered_map<int, vector<int>> byrow;
    for (int x = 0; x < (int)E.size(); ++x)
      for (long e = G.voff[E[x]]; e < G.voff[E[x] + 1]; ++e) byrow[G.vrow[e]].push_back(x);
    vector<int> comp(E.size(), -1);
    int nc = 0;
    for (int x = 0; x < (int)E.size(); ++x) {
      if (comp[x] >= 0) continue;
      vector<int> q{x};
      comp[x] = nc;
      for (size_t h = 0; h < q.size(); ++h)
        for (long e = G.voff[E[q[h]]]; e < G.voff[E[q[h]] + 1]; ++e)
          for (int y : byrow[G.vrow[e]]) if (comp[y] < 0) { comp[y] = nc; q.push_back(y); }
      long r1 = 0, r2 = 0, r3 = 0, us = 0;
      unordered_map<int, int> cnt;
      for (int y : q) for (long e = G.voff[E[y]]; e < G.voff[E[y] + 1]; ++e) cnt[G.vrow[e]]++;
      for (auto &kv : cnt) { if (kv.second == 1) ++r1; else if (kv.second == 2) ++r2; else ++r3; if (hs[kv.first] != syn[kv.first]) ++us; }
      fprintf(stderr, "  piece %d: %zu wrong elements; rows touched once %ld, twice %ld, more %ld; unsatisfied rows %ld\n    ", nc, q.size(), r1, r2, r3, us);
      vector<array<float, 3>> mem;
      for (int y : q) mem.push_back({(float)(G.voff[E[y] + 1] - G.voff[E[y]]), totv[E[y]], (float)hard[E[y]]});
      sort(mem.begin(), mem.end());
      for (auto &m : mem) fprintf(stderr, "w%d:%+.0f%s ", (int)m[0], m[1], m[2] ? "(1)" : "(0)");
      fprintf(stderr, "\n");
      ++nc;
    }
  };
  // After BP: score the decision and run the finishing steps that the options switch on, in this order:
  //   ef=2/3: erasure finish first (ef=3: and nothing else)
  //   fin:    flip search (or its codeword form when all rows hold)
  //   cyc:    cycle finish
  //   ge:     two-stage repair (with fin), then elimination
  //   ef=1:   erasure finish last                                     <- one=1 runs only this, with ef_uni
  //   guess:  guess-and-restart
  // Each step runs only while the run is not yet exact. Apart from the erasure finish, all are comparison only.
  auto evaluate = [&]() {
    long wrong = count_wrong();
    R.wrong = wrong;
    R.ok = (R.unsat == 0 && wrong == 0);
    R.silent = (R.unsat == 0 && wrong != 0);
    if (!R.ok && P.ef >= 2 && R.unsat <= P.ef_maxunsat) {
      if (ef_finish()) { R.ef_ok = true; R.ok = true; R.silent = false; R.wrong = 0; }
    }
    if (P.ef == 3) return;
    if (!R.ok && P.fin && R.unsat > 0 && R.unsat <= P.fin_maxu) {
      if (finish(false)) { R.fin_ok = true; R.ok = true; R.silent = false; R.wrong = 0; }
    } else if (!R.ok && P.fin && R.unsat == 0 && wrong != 0) {
      // weight != d is visible to Bob directly; weight == d with a wrong set is visible through the hash
      if (finish(true)) { R.fin_ok = true; R.cw_ok = true; R.ok = true; R.silent = false; R.wrong = 0; }
    }
    if (!R.ok && P.cyc && (R.unsat == 0 || R.unsat == 2)) {
      if (cyc_finish()) { R.cyc_ok = true; R.ok = true; R.silent = false; R.wrong = 0; }
    }
    if (!R.ok && P.verbose >= 1 && count_wrong() <= 12) {   // diagnosis: list a few wrong elements
      for (long j = 0; j < n; ++j)
        if (hard[j] != (j < d)) {
          int nus = 0;
          for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) nus += (hs[G.vrow[e]] != syn[G.vrow[e]]);
          fprintf(stderr, "  wrong element %ld: weight %ld, LLR %.1f, decided %d, unsatisfied rows %d" "\n", j, G.voff[j + 1] - G.voff[j], totv[j], (int)hard[j], nus);
        }
    }
    if (!R.ok && P.ge && P.fin && R.unsat > 0 && R.unsat <= P.fin_maxu) {
      if (finish2()) { R.fin_ok = true; R.cw_ok = true; R.ok = true; R.silent = false; R.wrong = 0; }
    }
    if (!R.ok && P.ge && R.unsat <= P.ge_maxunsat) {
      if (ge_finish()) { R.ge_ok = true; R.ok = true; R.silent = false; R.wrong = 0; }
    }
    if (!R.ok && P.ef == 1 && R.unsat <= P.ef_maxunsat) {
      if (ef_finish()) { R.ef_ok = true; R.ok = true; R.silent = false; R.wrong = 0; }
    }
    // Guess-and-restart (guess > 0; comparison only) for small trapping sets (a few unsatisfied rows, several
    // wrong elements, beyond the reach of the flip search): force one unreliable element of an unsatisfied row
    // to the other value (a prior offset of 25 beyond the usual prior, through `bias`) and let BP continue for
    // a few iterations; accept when every row is satisfied, the weight is d and the hash agrees.
    if (!R.ok && P.guess > 0 && R.unsat > 0 && R.unsat <= P.guess_maxu) {
      vector<int> evar(G.E);
      for (long j = 0; j < n; ++j)
        for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) evar[e] = (int)j;
      vector<pair<float, int>> cand;
      vector<char> seen(n, 0);
      for (long i = 0; i < G.l; ++i)
        if (hs[i] != syn[i])
          for (long a = G.coff[i]; a < G.coff[i + 1]; ++a) {
            const int v = evar[G.cedge[a]];
            if (!seen[v]) { seen[v] = 1; cand.push_back({fabsf(totv[v]), v}); }
          }
      sort(cand.begin(), cand.end());
      if ((int)cand.size() > P.guess) cand.resize(P.guess);
      const vector<float> sv2c = v2c, sc2v = c2v, stotv = totv;
      const vector<char> shard = hard, shs = hs;
      const long sunsat = R.unsat;
      for (auto &c : cand) {
        const int v = c.second;
        for (int sgn = 0; sgn < 2 && !R.ok; ++sgn) {
          const bool want1 = (sgn == 0) ? !shard[v] : (bool)shard[v];
          bias[v] = want1 ? -(L0 + 25.f) : 25.f;
          v2c = sv2c;
          c2v = sc2v;
          run_bp(P.guess_iters);
          ++R.guesses;
          bias[v] = 0.f;
          if (R.unsat == 0) {
            long w = 0;
            for (long j = 0; j < n; ++j) w += hard[j];
            if (w == d && count_wrong() == 0) { R.ok = true; R.guess_ok = true; R.silent = false; R.wrong = 0; }
          }
        }
        if (R.ok) break;
      }
      if (!R.ok) { v2c = sv2c; c2v = sc2v; totv = stotv; hard = shard; hs = shs; R.unsat = sunsat; }
    }
    // a silent error (all rows satisfied, wrong set) is caught by the 64-bit hash; it then counts as a failure
    if (!R.ok && P.verbose >= 1) diag_wrong();
  };

  // ---------------------------------------------------------------------------- the run itself
  run_bp(P.iters);
  R.unsat_bp = R.unsat;
  R.wrong_bp = count_wrong();
  R.ok_bp = (R.unsat == 0 && R.wrong_bp == 0);
  if (P.cmp && !R.ok_bp) {
    // chain comparison (cmp=1; comparison only): every chain of CH starts from the same BP result and the
    // result is put back after each; R records which chains succeeded and how long each took. Afterwards the
    // run goes on with the chain given by the options, as without cmp.
    const vector<char> shard = hard, shs = hs;
    const Result Rs = R;
    int mask = 0;
    double secs[NCH];
    for (int c = 0; c < NCH; ++c) {
      P.fin = CH[c].fin; P.cyc = CH[c].cyc; P.ge = CH[c].ge; P.ef = CH[c].ef; P.ef_uni = CH[c].uni;
      const auto tc = chrono::steady_clock::now();
      evaluate();
      secs[c] = chrono::duration<double>(chrono::steady_clock::now() - tc).count();
      if (R.ok) mask |= 1 << c;
      hard = shard; hs = shs;
      R = Rs;
    }
    P = P0;
    R.cmp_mask = mask;
    for (int c = 0; c < NCH; ++c) R.cmp_secs[c] = secs[c];
  }
  evaluate();

  // ---------------------------------------------------------------------------- a second attempt (retry > 0)
  // Before Bob asks for anything: BP once more from the beginning, damped (damping = retry), then the
  // finishing step. Damped BP takes another path and sometimes gets going where the first attempt did not;
  // it costs time and no bits. Of the two states the one with fewer unsatisfied rows is kept.
  if (!R.ok && P.retry > 0) {
    const vector<float> sv2c = v2c, sc2v = c2v, stotv = totv;
    const vector<char> shard = hard, shs = hs;
    const long sunsat = R.unsat;
    const float sdamp = damp;
    damp = (float)P.retry;
    fill(v2c.begin(), v2c.end(), L0);
    fill(c2v.begin(), c2v.end(), 0.f);
    run_bp(P.iters);
    R.retried = true;
    evaluate();
    if (R.ok) R.retry_ok = true;
    else if (R.unsat > sunsat) { v2c = sv2c; c2v = sc2v; totv = stotv; hard = shard; hs = shs; R.unsat = sunsat; damp = sdamp; }
  }

  // ---------------------------------------------------------------------------- the fallback: a second message
  // When the run still fails, Bob asks for more and Alice sends a block of new rows. There are two kinds, and
  // Bob picks one from what he can see (the extra rows and a 16-bit request are added to the cost):
  //   more rows (topup > 0): topup*l rows that continue the same sketch. The graph is rebuilt with the new
  //     rows appended, BP continues from its current messages, and the finishing step runs again. This is for
  //     a run in which BP did not get going: it was short of rows. If one such block was not enough, BP
  //     starts from the beginning after every further one, damped by at least 0.5: a state that more rows
  //     did not move is not worth continuing from.
  //   a check block (topup_chk > 0): for a run in which BP has converged and a few elements are wrong. More
  //     rows of the same sketch do little there, because the wrong elements are light and rarely get one of
  //     them. In a check block EVERY element takes one row. A row of the block that disagrees with Bob's
  //     answer holds a wrong element, so the light elements of those rows become unknowns of the finishing
  //     step (see `structural` in ef_finish), which solves them exactly with all rows. BP is not run again.
  //     The first block has topup_chk*l rows, every further one twice the one before.
  //   With both options given, Bob asks for a check block when at most 8 rows, or topup_chk_u of the rows,
  //   are unsatisfied, and for more rows otherwise.
  int chk_round = 0, more_round = 0;
  while (!R.ok && (P.topup > 0 || P.topup_chk > 0) && R.topups < P.topup_max) {
    const bool chk = P.topup_chk > 0 && (P.topup <= 0 || R.unsat <= max<long>(8, llround(P.topup_chk_u * (double)l0)));
    const long add = chk ? max<long>(64, llround(P.topup_chk * (double)l0 * (double)(1L << chk_round)))
                         : max<long>(1, llround(P.topup * (double)llround(P.ratio * d)));
    const int tk = chk ? 1 : (P.topup_k > 0 ? P.topup_k : 1);
    // more rows: a new block of `add` rows that continues the SAME ensemble: an element of base weight k gets
    // one more row in the block with probability k*add/l0 (decided by hash), so row loads and the weight
    // profile match what a sketch of l0+add rows would have had. Check block: every element joins.
    const long l_old = G.l;
    vector<long> nvoff(n + 1, 0);
    vector<int> nvrow;
    nvrow.reserve((size_t)G.E + (size_t)n * tk);
    vector<float> nv2c, nc2v;
    nv2c.reserve(nvrow.capacity());
    nc2v.reserve(nvrow.capacity());
    for (long j = 0; j < n; ++j) {
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) {
        nvrow.push_back(G.vrow[e]);
        nv2c.push_back(v2c[e]);
        nc2v.push_back(c2v[e]);
      }
      const bool join = chk ? true : (trng.uni() < min(1.0, (double)deg0[j] * (double)add / ((double)l0 * tk)));
      for (int t = 0; join && t < tk; ++t) {
        int r;
        bool dup;
        do {
          r = (int)(l_old + (long)trng.below(add));
          dup = false;
          for (int u = 0; u < t; ++u) if (tmp[u] == r) dup = true;
        } while (dup && add > tk);
        tmp[t] = r;
        nvrow.push_back(r);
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
    G.build_checks();
    tv.assign(G.E, 0.0);
    syn.assign(G.l, 0);
    for (long j = 0; j < d; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) syn[G.vrow[e]] ^= 1;
    R.bits += (double)add + 16;  // rows + a short "need more" request
    R.topups++;
    if (chk) {
      // Bob keeps his answer; the rows, old and new, are checked against it and the finishing step runs
      ++chk_round;
      R.chk_rounds++;
      chk_blocks.push_back({l_old, l_old + add});
      hs.assign(G.l, 0);
      for (long j = 0; j < n; ++j)
        if (hard[j]) for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) hs[G.vrow[e]] ^= 1;
      long unsat = 0;
      for (long i = 0; i < G.l; ++i) unsat += (hs[i] != syn[i]);
      R.unsat = unsat;
      if (P.verbose >= 1) fprintf(stderr, "  check block %d: %ld rows, unsatisfied rows now %ld\n", chk_round, add, unsat);
      evaluate();
    } else {
      // the first block did not help: start BP again, damped (only with the full fallback, topup_chk > 0, so
      // that the earlier experiments with topup alone still run as recorded)
      if (++more_round >= 2 && P.topup_chk > 0) {
        damp = max(damp, 0.5f);
        fill(v2c.begin(), v2c.end(), L0);
        fill(c2v.begin(), c2v.end(), 0.f);
      }
      run_bp(P.iters);
      evaluate();
    }
  }
  R.secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  return R;
}

// ======================================================================================== main
// Options are name=value pairs (see Params), applied left to right: one=1 overrides fin/cyc/ge/ef/ef_uni given
// before it, and later options override one=1. Unknown names are ignored.
int main(int argc, char **argv) {
  Params P;
  string kdstr, keys, keys_side = "b";
  bool bpt_given = false;   // bpt on the command line: the output line then also reports the time inside BP
  for (int i = 1; i < argc; ++i) {
    string a = argv[i];
    size_t eq = a.find('=');
    if (eq == string::npos) continue;
    string k = a.substr(0, eq), v = a.substr(eq + 1);
    if (k == "keys") keys = v;
    else if (k == "keys_side") keys_side = v;
    else if (k == "n") P.n = atol(v.c_str());
    else if (k == "d") P.d = atol(v.c_str());
    else if (k == "k") P.k = atoi(v.c_str());
    else if (k == "ratio") P.ratio = atof(v.c_str());
    else if (k == "wfrac") P.wfrac = atof(v.c_str());
    else if (k == "damp") P.damp = atof(v.c_str());
    else if (k == "dscale") P.dscale = atof(v.c_str());
    else if (k == "matrix") P.matrix = v;
    else if (k == "iters") P.iters = atoi(v.c_str());
    else if (k == "giveup") P.giveup = atoi(v.c_str());
    else if (k == "trials") P.trials = atoi(v.c_str());
    else if (k == "threads") P.threads = atoi(v.c_str());
    else if (k == "verbose") P.verbose = atoi(v.c_str());
    else if (k == "fast") P.fast = atoi(v.c_str());
    else if (k == "skip") P.skip = atoi(v.c_str());
    else if (k == "fin") P.fin = atoi(v.c_str());
    else if (k == "fin_depth") P.fin_depth = atoi(v.c_str());
    else if (k == "fin_maxu") P.fin_maxu = atoi(v.c_str());
    else if (k == "fin_nodes") P.fin_nodes = atol(v.c_str());
    else if (k == "fin_llr") P.fin_llr = atof(v.c_str());
    else if (k == "topup") P.topup = atof(v.c_str());
    else if (k == "topup_max") P.topup_max = atoi(v.c_str());
    else if (k == "bpt") { P.bpt = atoi(v.c_str()); bpt_given = true; }
    else if (k == "bpl") { P.bpl = atoi(v.c_str()); bpt_given = true; }
    else if (k == "topup_chk") P.topup_chk = atof(v.c_str());
    else if (k == "topup_chk_u") P.topup_chk_u = atof(v.c_str());
    else if (k == "retry") P.retry = atof(v.c_str());
    else if (k == "topup_k") P.topup_k = atoi(v.c_str());
    else if (k == "guess") P.guess = atoi(v.c_str());
    else if (k == "guess_iters") P.guess_iters = atoi(v.c_str());
    else if (k == "guess_maxu") P.guess_maxu = atoi(v.c_str());
    else if (k == "ge") P.ge = atoi(v.c_str());
    else if (k == "cyc") P.cyc = atoi(v.c_str());
    else if (k == "cyc_max") P.cyc_max = atoi(v.c_str());
    else if (k == "ef") P.ef = atoi(v.c_str());
    else if (k == "cmp") P.cmp = atoi(v.c_str());
    else if (k == "one") { if (atoi(v.c_str())) { P.fin = 0; P.cyc = 0; P.ge = 0; P.ef = 1; P.ef_uni = 1; } }   // BP, then the one finishing step
    else if (k == "ef_w") P.ef_w = atoi(v.c_str());
    else if (k == "ef_imax") P.ef_imax = atoi(v.c_str());
    else if (k == "ef_mem") P.ef_mem = atof(v.c_str());
    else if (k == "ef_free") P.ef_free = atoi(v.c_str());
    else if (k == "ef_o1") P.ef_o1 = atoi(v.c_str());
    else if (k == "ef_fam") P.ef_fam = atoi(v.c_str());
    else if (k == "ef_uni") P.ef_uni = atoi(v.c_str());
    else if (k == "ef_cw") P.ef_cw = atoi(v.c_str());
    else if (k == "ef_dense") P.ef_dense = min(128, atoi(v.c_str()));
    else if (k == "ef_maxunsat") P.ef_maxunsat = atol(v.c_str());
    else if (k == "ge_maxu") P.ge_maxu = atoi(v.c_str());
    else if (k == "ge_free") P.ge_free = atoi(v.c_str());
    else if (k == "ge_kw") P.ge_kw = atoi(v.c_str());
    else if (k == "ge_sets") P.ge_sets = atoi(v.c_str());
    else if (k == "ge_s2") P.ge_s2 = atoi(v.c_str());
    else if (k == "ge_o2") P.ge_o2 = atoi(v.c_str());
    else if (k == "ge_o3") P.ge_o3 = atoi(v.c_str());
    else if (k == "ge_maxunsat") P.ge_maxunsat = atol(v.c_str());
    else if (k == "seed") P.seed = strtoull(v.c_str(), 0, 10);
    else if (k == "kdist") {
      kdstr = v;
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
  // keys=<file>: a real one-way instance cut from a part file of the two-way study (written by
  // ../../twoway/fpdf/eth_split: "FPDFKEYS", three 64-bit counts, then the 64-bit ids of the common entries,
  // of the entries only in the first snapshot and of those only in the second). B is one snapshot's part
  // (keys_side=b: the second, default; a: the first), A is the common entries, so the missing elements are
  // that snapshot's own entries. n and d are set from the file.
  if (!keys.empty()) {
    FILE *kf = fopen(keys.c_str(), "rb");
    char mg[8];
    int64_t h[3];
    if (!kf || fread(mg, 1, 8, kf) != 8 || memcmp(mg, "FPDFKEYS", 8) != 0 || fread(h, sizeof h[0], 3, kf) != 3) {
      fprintf(stderr, "keys: cannot read %s\n", keys.c_str());
      return 1;
    }
    vector<u64> all((size_t)(h[0] + h[1] + h[2]));
    if (fread(all.data(), 8, all.size(), kf) != all.size()) { fprintf(stderr, "keys: short file %s\n", keys.c_str()); return 1; }
    fclose(kf);
    const bool sa = (keys_side == "a");
    const size_t own0 = (size_t)(sa ? h[0] : h[0] + h[1]), nown = (size_t)(sa ? h[1] : h[2]);
    g_keys.assign(all.begin() + own0, all.begin() + own0 + nown);        // the missing elements first
    g_keys.insert(g_keys.end(), all.begin(), all.begin() + (size_t)h[0]);   // then the common ones
    P.n = (long)g_keys.size();
    P.d = (long)nown;
  }
  // trials are independent; trial i gets a seed from (seed, i + skip), so a result does not depend on threads
  vector<Result> res(P.trials);
  atomic<int> next{0};
  vector<thread> th;
  for (int t = 0; t < P.threads; ++t)
    th.emplace_back([&]() {
      for (;;) {
        int i = next++;
        if (i >= P.trials) break;
        u64 s = P.seed * 1000003ULL + (u64)(i + P.skip) * 7919ULL + 12345;
        res[i] = run_trial(P, s);
      }
    });
  for (auto &t : th) t.join();
  // ---- sums and maxima over the trials, then the JSON line
  int ok = 0, okbp = 0, silent = 0, finused = 0, finok = 0, tops = 0, cwok = 0, gok = 0, geok = 0, cycok = 0;
  long cycdim = 0, cyccore = 0;
  int efok = 0;
  int cmpok[NCH] = {0};
  double cmpsec[NCH] = {0};
  long efcore = 0, efdim = 0, efforced = 0, efinact = 0;
  double efsecs = 0;
  long gemaxu = 0, gemaxfree = 0;
  int geord[4] = {0, 0, 0, 0};
  long gtot = 0;
  double its = 0, bits = 0, secs = 0, maxlist = 0;
  string fails = "[";
  int nf = 0;
  for (int i = 0; i < P.trials; ++i) {
    auto &r = res[i];
    ok += r.ok; okbp += r.ok_bp; silent += r.silent; its += r.iters; bits += r.bits; secs += r.secs;
    cycok += r.cyc_ok; cycdim = max(cycdim, r.cyc_dim); cyccore = max(cyccore, r.cyc_core);
    efok += r.ef_ok; efcore = max(efcore, r.ef_core); efdim = max(efdim, r.ef_dim); efforced = max(efforced, r.ef_forced);
    efinact = max(efinact, r.ef_inact); efsecs = max(efsecs, r.ef_secs);
    for (int c = 0; c < NCH; ++c) { cmpok[c] += r.ok_bp || ((r.cmp_mask >> c) & 1); cmpsec[c] = max(cmpsec[c], r.cmp_secs[c]); }
    finused += r.fin_used; finok += r.fin_ok; tops += r.topups; cwok += r.cw_ok; gok += r.guess_ok; gtot += r.guesses; geok += r.ge_ok; gemaxu = max(gemaxu, r.ge_u); gemaxfree = max(gemaxfree, r.ge_freedim); if (r.ge_ok) geord[max(0, min(3, r.ge_order))]++;
    maxlist = max(maxlist, (double)r.fin_list);
    if (!r.ok_bp && nf < 24) {
      char buf[200];
      snprintf(buf, sizeof buf, "%s{\"t\":%d,\"unsat\":%ld,\"wrong\":%ld,\"list\":%ld,\"nodes\":%ld,\"ok\":%d,\"top\":%d,\"cmp\":%d}", nf ? "," : "", i + P.skip,
               r.unsat_bp, r.wrong_bp, r.fin_list, r.fin_nodes, (int)r.ok, r.topups, r.cmp_mask);
      fails += buf;
      ++nf;
    }
  }
  fails += "]";
  string cmpstr;
  if (P.cmp) {
    char b2[64];
    cmpstr = "\"cmp_ok\":[";
    for (int c = 0; c < NCH; ++c) { snprintf(b2, sizeof b2, "%s%d", c ? "," : "", cmpok[c]); cmpstr += b2; }
    cmpstr += "],\"cmp_secs\":[";
    for (int c = 0; c < NCH; ++c) { snprintf(b2, sizeof b2, "%s%.2f", c ? "," : "", cmpsec[c]); cmpstr += b2; }
    cmpstr += "],";
  }
  // Cost and limit. The limit is log2 C(n, d) bits (lb_bits). A first message costs l + 96 bits (sketch, 64-bit
  // check, 32-bit |A|) plus the dense rows (base_bits); avg_bits adds the top-ups actually sent.
  // cost_over_lb = avg_bits / lb_bits is the "cost / limit" of REPORT.md.
  //
  // JSON keys. Options echoed: n, d, kavg (average weight of the mix), kdist, ratio, matrix, wfrac, l (rows).
  // Counts over the trials: trials, ok (exact at the end), ok_bp (exact after BP alone), silent (all rows
  // satisfied, set wrong: caught by the check, counted as failed); runs settled by each older step: fin_used
  // (flip search was called), fin_ok, cw_ok (its codeword form or finish2), guess_ok and guesses (BP restarts),
  // ge_ok with ge_orders (how many settled with 0/1/2/3 free columns flipped), ge_maxu, ge_maxfree, cyc_ok,
  // cyc_maxdim, cyc_maxcore; ef_ok for the erasure finish, with maxima over trials of its core columns,
  // inactivated columns, free columns, elements fixed by peeling and seconds (ef_max*). max_list: largest
  // candidate list of any finishing step. topups: rounds used in total. avg_iters, avg_secs: per trial.
  // Cost: base_bits, avg_bits, lb_bits, base_over_lb, cost_over_lb (see above).
  // cmp=1 only: cmp_ok[c] = runs exact with chain CH[c] (BP-exact runs included), cmp_secs[c] = its longest call.
  // bp_fails: the first 24 trials that BP alone did not finish: t (trial index), unsat and wrong after BP,
  // list (fin_list), nodes (flip search), ok (exact at the end), top (top-ups), cmp (cmp_mask).
  // Keys that appear only when their option is given: keys_side (real keys); ef_cw with chain_ok (runs
  // settled through a closed chain); retry with retried (runs that made the second attempt) and retry_ok
  // (runs it made exact); bpl, bpt with avg_bp_secs (seconds inside BP per trial); topup_chk with chk_blocks
  // (check blocks sent), chk_runs (runs that got one), fb_runs (runs that asked for a second message of
  // either kind), fb_max (most requests of one run) and ok_one (runs exact with the first message alone).
  const long l = llround(P.ratio * P.d);
  double lb = lchoose(P.n, P.d) / log(2.0);
  double kavg = P.k;
  if (!P.kdist.empty()) { kavg = 0; for (auto &kd : P.kdist) kavg += kd.first * kd.second; }
  printf("{\"n\":%ld,\"d\":%ld,\"kavg\":%.3f,\"kdist\":\"%s\",\"ratio\":%.3f,\"matrix\":\"%s\",\"wfrac\":%.3f,\"l\":%ld,"
         "\"trials\":%d,\"ok\":%d,\"ok_bp\":%d,\"silent\":%d,\"fin_used\":%d,\"fin_ok\":%d,\"cw_ok\":%d,\"guess_ok\":%d,\"guesses\":%ld,\"ge_ok\":%d,\"ge_orders\":[%d,%d,%d,%d],\"ge_maxu\":%ld,\"ge_maxfree\":%ld,\"max_list\":%.0f,\"topups\":%d,"
         "\"avg_iters\":%.1f,\"avg_secs\":%.2f,\"base_bits\":%ld,\"avg_bits\":%.1f,\"lb_bits\":%.0f,"
         "\"base_over_lb\":%.4f,\"cost_over_lb\":%.4f,\"cyc_ok\":%d,\"cyc_maxdim\":%ld,\"cyc_maxcore\":%ld,\"ef_ok\":%d,\"ef_maxcore\":%ld,\"ef_maxinact\":%ld,\"ef_maxfree\":%ld,\"ef_maxforced\":%ld,\"ef_maxsecs\":%.2f,%s\"bp_fails\":%s",
         P.n, P.d, kavg, kdstr.c_str(), P.ratio, P.matrix.c_str(), P.wfrac, l, P.trials, ok, okbp, silent, finused, finok, cwok, gok, gtot, geok, geord[0], geord[1], geord[2], geord[3], gemaxu, gemaxfree,
         maxlist, tops, its / P.trials, secs / P.trials, l + 96 + P.ef_dense, bits / P.trials, lb, (l + 96 + P.ef_dense) / lb, bits / P.trials / lb,
         cycok, cycdim, cyccore, efok, efcore, efinact, efdim, efforced, efsecs, cmpstr.c_str(), fails.c_str());
  if (!keys.empty()) printf(",\"keys_side\":\"%s\"", keys_side.c_str());   // a run on real keys
  if (P.ef_cw) {   // closed chains switched on: chain_ok = runs settled through one
    int chainok = 0;
    for (int i = 0; i < P.trials; ++i) chainok += res[i].ef_chain;
    printf(",\"ef_cw\":1,\"chain_ok\":%d", chainok);
  }
  if (P.retry > 0) {   // second BP attempt switched on: runs that needed it, runs it made exact
    int tried = 0, rok = 0;
    for (int i = 0; i < P.trials; ++i) { tried += res[i].retried; rok += res[i].retry_ok; }
    printf(",\"retry\":%g,\"retried\":%d,\"retry_ok\":%d", P.retry, tried, rok);
  }
  if (bpt_given) {   // bpt given: threads inside a BP run, and the seconds inside BP per trial
    double bps = 0;
    for (int i = 0; i < P.trials; ++i) bps += res[i].bp_secs;
    if (P.bpl > 0) printf(",\"bpl\":%d", P.bpl);
    printf(",\"bpt\":%d,\"avg_bp_secs\":%.2f", P.bpt, bps / P.trials);
  }
  if (P.topup_chk > 0) {   // check blocks switched on: how many were asked for, in how many runs
    int rounds = 0, runs = 0;
    for (int i = 0; i < P.trials; ++i) { rounds += res[i].chk_rounds; runs += res[i].chk_rounds > 0; }
    printf(",\"topup_chk\":%g,\"chk_blocks\":%d,\"chk_runs\":%d", P.topup_chk, rounds, runs);
    // the fallback as a whole (both kinds): runs that asked for more at least once, the most requests of
    // one run, and the runs that were exact with the first message alone
    int fb = 0, fbmax = 0, ok1 = 0;
    for (int i = 0; i < P.trials; ++i) { fb += res[i].topups > 0; fbmax = max(fbmax, res[i].topups); ok1 += res[i].ok && res[i].topups == 0; }
    printf(",\"fb_runs\":%d,\"fb_max\":%d,\"ok_one\":%d", fb, fbmax, ok1);
  }
  printf("}\n");
  if (g_list_calls > 0)
    fprintf(stderr, "short list: called %ld times, gave the answer %ld times, disagreements with the true answer %ld\n",
            g_list_calls.load(), g_list_hits.load(), g_list_mism.load());
  return 0;
}
