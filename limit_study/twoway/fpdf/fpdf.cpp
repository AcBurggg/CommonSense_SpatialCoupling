// fpdf.cpp -- simulator of FP-DF ("fingerprint decode-and-forward"), a four-message two-way set
// intersection protocol built only from one-bit-per-row sketches. Background: ../../REPORT.md, Part 2,
// and NOTES.md in this folder.
//
// IDEA. A one-bit sketch of raw elements cannot be decoded two-way: an element of A\B is unknown to Bob,
// so its column is noise to him. Message 1 is therefore a one-bit sketch of FINGERPRINT COUNTS. Every
// element is hashed to a fingerprint in [0, M), and Bob can list all M fingerprints, so the unknown
// elements of A\B become ordinary sparse unknowns ("Alice has one more element at fingerprint v") that he
// decodes together with his own unique elements in one BP run. After that no message needs a code.
//
// THE PROTOCOL, MESSAGE BY MESSAGE (the banners "----- ... -----" in run_trial follow this order)
//   fingerprints  fp(e) = (mix64(id ^ fps) * M) >> 64, a number in [0, M), M = c * |A| (option c).
//                 cA[v], cB[v] = how many of Alice's / Bob's elements have fingerprint v.
//   msg 1  A->B   Alice writes Gray(cA[v] mod 4) as two "virtual bits" (v,0), (v,1) per fingerprint; the
//                 column id of virtual bit (v,j) is 2v+j. She sends H * (those bits), one parity bit per
//                 row, where H is sparse and the number of rows of each column is drawn from the mix kd0
//                 (gen_col). Plus |A| (32 bits) and a hash of her Gray vector (64 bits; 32 with ge=0).
//                 Number of rows l0 = eta0 * entropy1(...), the entropy of Bob's decoding problem.
//                 Bob XORs his own sketch: the result is the syndrome of the virtual bits that differ.
//                 The unknowns of Bob's BP run, at a fingerprint v where he holds o = cB[v]:
//                   "up"   Alice holds o+1 (an element of A\B landed on v): bit (v, o&1),   prior a/M;
//                   "down" Alice holds o-1 (one of Bob's o is unique):      bit (v, 1-(o&1)), prior o*b/|B|,
//                          present only when o > 0.
//                 Gray(o+1) and Gray(o-1) differ from Gray(o) in different bits, so one binary BP run
//                 (struct Dec) returns the signed difference delta_v = cB[v] - cA[v] at every v.
//                 After BP the decoder tries, in this order: add second Gray bits as variables
//                 (extend_pass), restart from the priors, Dec::finish, Dec::repair_subset, Dec::ge_finish,
//                 residual matching, Dec::cw_fix. Then the hash of Alice's Gray vector is checked.
//   top-ups       If that check fails, Bob asks for more rows: blocks of extra rows (gen_top,
//                 Dec::add_block) appended to the same sketch ("rateless"); +2 messages per request, at
//                 most topup_max requests. Then the run is flagged as failed (fail_stage 1).
//   msg 2  B->A   No sketch. Bob now knows cA = cB - delta, hence which fingerprints Alice occupies.
//                 (a) designation: the fingerprints with delta < 0 (she holds something he lacks), as a
//                     subset of her occupied fingerprints: log2 C(#occupied, #named) + 16 bits;
//                 (b) ties: at a named fingerprint where she holds m >= 2 elements, the number of common
//                     ones (log2 m bits), and ONE dense GF(2) syndrome over all such buckets
//                     (#unknowns - #buckets + 24 bits) that Alice solves by Gaussian elimination;
//                 (c) the list of Bob's AMBIGUOUS buckets (delta > 0, but he holds more than delta elements
//                     there and cannot tell which are unique), as a subset of her occupied fingerprints,
//                     plus a salt per bucket;
//                 (d) the mismatch finder: 2t Reed-Solomon syndromes over GF(2^m) of a per-fingerprint
//                     content hash. Alice locates the fingerprints where the two sides' presumed-common
//                     elements differ, which are mostly HIDDEN PAIRS (an element of A\B and one of B\A on
//                     the same fingerprint: the counts agree, so message 1 cannot see them).
//   msg 3  A->B   per listed ambiguous bucket a t-bit salted hash of each of her elements there; the
//                 fingerprints the finder located, with a 32-bit hash of every element she holds there;
//                 the 64-bit hash of her result.
//   msg 4  B->A   the 64-bit hash of his result; per located fingerprint, which of her elements there have
//                 no partner (one bit per element, at least 8 bits).
//   repair pass   (option repair=1, off by default; NOTES.md, "Repair pass") Three unique elements on one
//                 fingerprint are the case the four messages do not settle; without the option such a run
//                 is flagged. With it: message 2 also carries a check of the counts Bob believes Alice has
//                 (Reed-Solomon syndromes), and its tie syndrome is split into groups; the fingerprints
//                 where his belief is wrong or a group cannot be solved ("suspects") are settled from
//                 scratch in messages 3 and 4 like the located ones; and if the two result hashes still
//                 differ, a second finder over the final results travels in message 4 and is answered in
//                 messages 5 and 6.
//
// FILE LAYOUT
//   1. small helpers: mix64 (the hash), Rng, lchoose, h2, gray / ungray
//   2. Params            options; which ones are the method and which are for experiments: see there
//   3. gen_col, gen_top  the sparse matrix of message 1 (base rows, top-up rows)
//   4. Graph, Dec        BP syndrome decoder with priors, and its finishing steps
//   5. GF, berlekamp_massey, forney_syndromes   finite field arithmetic of the mismatch finder
//   6. Result            per-trial numbers (costs per message, counters)
//   7. run_trial         one instance, both parties, all four messages
//   8. parse_kd, main    options, trial threads, one JSON line of averages (keys explained above printf)
//
// SIMULATION CONVENTIONS. Common = n, |A| = n + a, |B| = n + b. Element index i in [0, n + a + b):
// i < n common, n <= i < n + a only Alice's, i >= n + a only Bob's. Limit LB = log2 C(|A|, a) +
// log2 C(|B|, b) (eq. (6) of the paper). 1 KB = 8000 bits. Both parties run in one process; the costs are
// counted from what the messages would contain.
//
// WHAT IS COMPARED WITH THE TRUE ANSWER INSTEAD OF BEING CARRIED OUT (the bits are charged in every case)
//   - The hash of Alice's Gray vector (message 1): the decoded bits are compared with the true ones.
//   - Every place where that hash picks one of several candidate solutions (Dec::finish, ge_finish,
//     cw_fix, repair_subset): the true candidate is taken if it is in the list a real decoder would try.
//   - The 32-bit hashes at the fingerprints the finder located: the from-scratch comparison of message 3/4
//     is replaced by the true membership.
//   - The 64-bit hashes of the two results (messages 3, 4): the two kept sets are compared directly.
//   - Alice's estimates of a and b are the true values times factors (est, est_a, est_b, est_sigma);
//     Bob's re-estimate is computed from the sketch.
//   - The designation, the ambiguous-bucket list and the found fingerprints are charged at their ideal
//     coded length; no coder is run.
//   Carried out for real: BP on the actual sparse matrix, the tie elimination, the RS syndromes,
//   Berlekamp-Massey and its root search, the salted hashes of the ambiguous buckets.
//
// Build (as in runs/regress.sh): g++ -O3 -march=native -ffast-math -std=c++17 -fopenmp -o fpdf fpdf.cpp -lpthread
#include <algorithm>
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

// ---------------------------------------------------------------------------------------------------
// 1. Small helpers
// mix64: the 64-bit hash (splitmix64 finaliser) behind every id, fingerprint, column and salted hash.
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
// Rng: deterministic stream from a seed; below(n) is uniform in [0, n), uni() uniform in [0, 1).
struct Rng {
  u64 s;
  u64 next() { return s = mix64(s); }
  u64 below(u64 n) { return (u64)(((__uint128_t)next() * n) >> 64); }
  double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};
// KDist: a column-weight mix, pairs (number of rows k, share of columns), written "k:share,k:share,..."
typedef vector<pair<int, double>> KDist;
// lchoose = ln C(n, k) (natural log; divided by log(2) where bits are wanted); h2 = binary entropy in bits
static double lchoose(double n, double k) {
  if (k <= 0 || k >= n) return 0;
  return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
}
static double h2(double p) {
  if (p <= 0 || p >= 1) return 0;
  return -(p * log2(p) + (1 - p) * log2(1 - p));
}
// Gray code of a count mod 4 (00, 01, 11, 10): neighbouring counts differ in exactly one bit, and +1 and
// -1 flip different bits. ungray inverts it for 2-bit values, which is all it is used for.
static inline int gray(int x) { return x ^ (x >> 1); }
static inline int ungray(int g) { return g ^ (g >> 1); }

// ---------------------------------------------------------------------------------------------------
// 2. Options (command line key=value; defaults below)
// Groups: [method] defines the protocol and its decoder; [est] models how well the difference sizes are
// known; [run] trial bookkeeping; [diag] diagnosis only; [unused] read and printed, no effect.
struct Params {
  long n = 100000, a = 1000, b = 1000;   // [method] common elements, Alice's unique, Bob's unique
  double c = 12;        // [method] fingerprint range M = c * |A|
  double eta0 = 1.25;   // [method] message-1 rows per bit of model entropy (entropy1 in run_trial)
  double eta2 = 1.19;   // [unused] rows of a message-2 sketch; message 2 has no sketch
  KDist kd0, kd2;       // [method] kd0: column-weight mix of message 1 (parsed from kd0s); kd2 [unused]
  string kd0s, kd2s;
  // [method] iters: BP iterations per run; giveup: stop when the unsatisfied count has not improved for this
  // many. [run] trials, threads (trials run in parallel). [diag] verbose 1-3: per-trial lines and traces on
  // stderr; stage <= 1: stop after message 1.
  int iters = 500, giveup = 60, trials = 8, threads = 3, verbose = 0, stage = 9;
  // [method] top-ups: block size = topup * l0 rows, the k-th request is topup * topup_grow^k * l0 rows
  double topup = 0.03, topup_grow = 1.0;
  int cold_retry = 1;   // [method] after a top-up: if the warm continuation fails, restart BP from the priors
  // [method] elimination finish (Dec::ge_finish) for small leftovers of message 1, as in ../../oneway/irr/osim.cpp.
  // ge: on/off; ge_maxu: largest candidate set; ge_sets: random column orders tried; ge_o2, ge_o3: the
  // list includes 2 (3) flipped free columns only while there are at most this many free columns; ge_kw:
  // columns of at most this weight next to unsatisfied rows join the candidate set.
  int ge = 1, ge_maxu = 6000, ge_sets = 16, ge_o2 = 1200, ge_o3 = 128, ge_kw = 3;
  // [method] with at most ge_s2 unsatisfied rows, light columns two steps away from them join too. Off: rows
  // hold ~300 variables here, so a second level of such candidates is far too many.
  int ge_s2 = 0;
  long ge_maxunsat = 400;   // [method] try the elimination finish only with at most this many unsatisfied rows
  int topup_max = 3;        // [method] top-up requests before the run is flagged
  // [method] eps_min: smallest assumed row error rate in BP (see cscale in run_trial). [est] est: factor on
  // both of Alice's estimates.
  double eps_min = 2e-5, est = 1.0;
  // [est] Estimated difference sizes. Alice sizes message 1 from a_hat = a * est * est_a * exp(est_sigma * N(0,1))
  // (same for b, independent noise), times (1 + margin). Bob does not need her estimates: he knows a - b =
  // |A| - |B| exactly once message 1 arrives, and the weight of the syndrome gives him a + b (reest = 1).
  double est_a = 1.0, est_b = 1.0, est_sigma = 0.0, margin = 0.0;
  int reest = 1;
  double eta_top = 0;   // [method] a failed first decode asks for rows up to eta_top * (entropy at Bob's re-estimate); 0 = eta0
  // ... plus top_slope * (shortfall - top_dead), shortfall = (rows needed) / (rows received) - 1: a sketch that
  // was built for too few differences has rows that are too dense for the true sizes, and the rows added
  // later inherit that density, so the catch-up has to be more than proportional (batch e11)
  double top_slope = 1.0, top_dead = 0.05;
  // [method] BP damping: new variable-to-check message = damp * old + (1 - damp) * new (0 = off, plain flooding).
  // With rows that hold thousands of variables (sparse differences) undamped flooding BP oscillates: in one
  // iteration hundreds of unflipped variables switch on together, in the next all of them switch off again,
  // and the run never starts although the code has room to spare (batch eth3, trace in eth_tr.sh).
  double damp = 0;
  int omp = 1;   // [run] threads inside one BP run (large instances; the arithmetic and its order are unchanged)
  // [run] Real keys: keys=<part file of eth_split> replaces the random elements (and n, a, b) by the ids in the file.
  // [est] est_a_abs / est_b_abs: Alice's estimates of a and b as absolute numbers (e.g. total / number of parts:
  // she does not know the sizes of one part); 0 = use est, est_a, est_b.
  string keys;
  double est_a_abs = 0, est_b_abs = 0;
  // [method] Dec::finish: search depth, largest unsatisfied set it starts from / passes through.
  // resid_max: residual matching of message 1 runs with at most this many unsatisfied rows.
  int fin_depth = 4, fin_maxu = 60, resid_max = 200;
  int qbits = 12;       // [unused]
  int extend = 2;       // [method] 0 off, 1 add the second Gray bits and continue warm, 2 also restart cold if needed
  long fin_nodes = 2000000;   // [method] Dec::finish: search budget (nodes)
  double fin_llr = 10.0;      // [method] Dec::finish, repair_subset: only variables with |LLR| <= fin_llr are flipped
  u64 seed = 1;   // [run] base seed; trial i uses seed * 1000003 + (i + skip) * 7919 + 4242
  int skip = 0;   // [run] offset of the trial index (to replay one trial of a batch)
  double ftail = 1e-4;   // [method] mismatch finder: sized for t pairs with P(more than t hidden pairs) < ftail
  int fextra = 0;        // ... plus this many
  // [method] Repair pass (NOTES.md, "Repair pass"). Off by default: a run with a bucket the four messages
  // cannot settle (three unique elements on one fingerprint) is then flagged. repair = 1: nothing aborts
  // when a bucket cannot be read; such buckets are settled from scratch like the ones the finder locates,
  // and if the two result hashes still differ a second finder over all fingerprints follows (+2 messages;
  // rep_base = its capacity before what the parties know went wrong is added).
  // tie_groups: the tie buckets of message 2 (b) are spread over this many syndromes, so that a bucket that
  // cannot be solved spoils only its group (0: one syndrome without repair, one per 48 tie buckets with it);
  // tie_red: redundancy bits per syndrome.
  int repair = 0, tie_groups = 0, tie_red = 24, rep_base = 16;
};

// ---------------------------------------------------------------------------------------------------
// 3. The sparse matrix of message 1
// A column is a function of (seed, column id) only, so both parties compute the same one. Its weight k
// (number of rows) is drawn from the mix kd, then k distinct rows in [0, l).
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
// Top-up block number blk of `add` rows: a column of base weight deg gets one row in it with probability
// deg*add/l0 (so the block has the row density of the base rows); returns that row in [0, add), or -1.
static int gen_top(u64 seed, int blk, u64 id, int deg, long add, long l0) {
  Rng r{mix64(seed ^ mix64(id + 0x9e3779b97f4a7c15ULL * (u64)(blk + 1)) ^ 0x5851f42d4c957f2dULL)};
  if (r.uni() < min(1.0, (double)deg * (double)add / (double)l0)) return (int)r.below((u64)add);
  return -1;
}

// ---------------------------------------------------------------------------------------------------
// 4. BP decoder
// Graph: the sparse matrix in both directions. n variables (columns), l rows (checks), E edges.
// The rows of variable j are vrow[voff[j] .. voff[j+1]); edge e is the e-th entry of vrow.
// The edges of row i are cedge[coff[i] .. coff[i+1]) (edge numbers, i.e. indices into vrow).
struct Graph {
  long n = 0, l = 0, E = 0;
  vector<long> voff;
  vector<int> vrow;
  vector<long> coff;
  vector<int> cedge;
  // build the row-side index from the variable-side lists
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

// Dec: BP syndrome decoder with per-variable priors and (optionally) unreliable rows. It finds the sparse
// set of variables that are flipped (= 1) given the syndrome syn (parity of the flipped variables in each
// row). In FP-DF its variables are Bob's "up" and "down" virtual bits of message 1. LLRs are
// ln(P(0)/P(1)): positive means "not flipped".
// Life cycle: fill seed, kd, l0, vid, prior; build(); set syn; run(); then the finishing steps
// (finish, repair_subset, ge_finish, cw_fix), and add_block / add_vars / reset between attempts.
struct Dec {
  u64 seed = 0;              // seed of the matrix (the same at both parties)
  const KDist *kd = nullptr; // column-weight mix
  long nv = 0, l0 = 0;       // number of variables; rows of the base sketch (before any top-up)
  vector<u64> vid;           // column id of each variable (here 2v+j: virtual bit j of fingerprint v)
  vector<float> prior;       // prior LLR ln((1-p)/p)
  vector<long> blk;          // sizes of the top-up blocks
  Graph G;
  vector<unsigned char> deg0;   // weight of each column in the base rows (sets its top-up probability)
  vector<char> syn, hard, hs;   // syndrome received; current decision (1 = flipped); syndrome of `hard`
  vector<float> v2c, c2v, totv, tvf, xbuf;   // messages per edge; posterior LLR per variable; scratch
  vector<int> evar;          // edge -> variable (built on demand by need_evar)
  float cscale = 1.0f;     // 1 - 2*eps (row reliability)
  float damp = 0.f;        // see Params::damp
  long unsat = 0;          // rows where hs != syn
  long fin_list = 0;       // largest candidate list a finishing step had to choose from (hash size check)
  int iters = 0;           // BP iterations run in total

  // all rows of column id: base rows, then one possible row in each top-up block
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
  // build the graph over the base rows and start every message at the prior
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
  // append a top-up block of `add` rows; existing messages are kept (warm continuation), a new edge starts
  // from the variable's current posterior LLR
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
  // forget all messages: the next run starts cold, from the priors
  void reset() {
    for (long j = 0; j < nv; ++j)
      for (long e = G.voff[j]; e < G.voff[j + 1]; ++e) { v2c[e] = prior[j]; c2v[e] = 0.f; }
  }
  // Flooding BP (tanh rule) from the current messages. Each iteration: check-to-variable messages for all
  // rows (a row whose syndrome bit is 1 flips the sign; cscale shrinks every row's product, which models
  // rows that are wrong with probability eps), then variable-to-check messages and hard decisions, then
  // the number of unsatisfied rows. Stops at 0 unsatisfied rows, after max_iters, or when the best count
  // has not improved for `giveup` iterations. The omp loops only split work; the result does not depend
  // on the number of threads.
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
  // ---- finishing steps after BP: helpers ----
  // flip one decision and keep hs and unsat up to date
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
  // ---- finishing step: elimination (option ge) ----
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
  // Local names: Ts = the thresholds T tried; ord = U with |LLR|, sorted to give the first column order;
  // rid = row -> index among the rows U touches; A = those rows as bit vectors over U plus one column for
  // the right-hand side (bit rb); tested = candidates in the list (for the hash size); outside = wrong
  // decisions outside U (if any, no candidate in U can be right).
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
      if (P.verbose >= 2) {   // diagnosis only (uses the truth)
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
  // ---- finishing step: small flip sets ----
  // Depth-first search for sets of at most fin_depth low-|LLR| variables whose flips satisfy EVERY row:
  // take the first unsatisfied row, try each uncertain variable in it, recurse on the new unsatisfied
  // set. All solutions found are the list; the hash picks among them (simulated: the true one is taken).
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
  // ---- finishing step: low-weight codewords ----
  // Used when every row is satisfied but the answer may still be wrong. Lists the flip sets of 2 or 3
  // variables, one of them currently flipped, whose columns add up to zero (two identical columns, or
  // one column equal to the sum of two others): flipping such a set keeps every row satisfied. The hash
  // picks (simulated: the set that makes the answer true is taken). colkey = hash of a sorted column.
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
  // ---- finishing step: single flips ----
  // single flips whose whole column is unsatisfied (e.g. one of two identical columns); hash picks
  // (simulated: a candidate is flipped only where its decision is wrong).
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

// ---------------------------------------------------------------------------------------------------
// 5. Finite field of the mismatch finder (message 2, part d)
// GF(2^m) for the mismatch finder (m = 20, 24, 28 or 32; the polynomials are irreducible, checked with
// Rabin's test) and Berlekamp-Massey: the shortest recurrence C with sum_i C_i S_(n-i) = 0, C_0 = 1.
// m is the smallest size with M + 1 < 2^m, so every fingerprint v has its own locator X_v = v + 1 != 0.
// An element of the field is a u64 holding m bits; poly is the reduction polynomial.
struct GF {
  int m = 24;
  u64 poly = 0;
  static GF make(long M) {
    GF F;
    if ((u64)M + 1 < ((u64)1 << 20)) { F.m = 20; F.poly = ((u64)1 << 20) | 0x9; }
    else if ((u64)M + 1 < ((u64)1 << 24)) { F.m = 24; F.poly = ((u64)1 << 24) | 0x1B; }
    else if ((u64)M + 1 < ((u64)1 << 28)) { F.m = 28; F.poly = ((u64)1 << 28) | 0x9; }
    else { F.m = 32; F.poly = ((u64)1 << 32) | 0x8D; }
    return F;
  }
  u64 mask() const { return ((u64)1 << m) - 1; }
  u64 mul(u64 a, u64 b) const {
    u64 r = 0;
    for (int i = 0; i < m; ++i) {
      if ((b >> i) & 1) r ^= a;
      a <<= 1;
      if ((a >> m) & 1) a ^= poly;
    }
    return r;
  }
  u64 inv(u64 a) const {
    u64 r = 1, e = mask() - 1;
    while (e) { if (e & 1) r = mul(r, a); a = mul(a, a); e >>= 1; }
    return r;
  }
};
static vector<u64> berlekamp_massey(const GF &F, const vector<u64> &S) {
  vector<u64> C{1}, B{1};
  int L = 0, mm = 1;
  u64 bb = 1;
  for (int n = 0; n < (int)S.size(); ++n) {
    u64 d = S[n];
    for (int i = 1; i <= L && i < (int)C.size(); ++i) d ^= F.mul(C[i], S[n - i]);
    if (d == 0) { ++mm; continue; }
    const vector<u64> T = C;
    const u64 coef = F.mul(d, F.inv(bb));
    if (C.size() < B.size() + mm) C.resize(B.size() + mm, 0);
    for (size_t i = 0; i < B.size(); ++i) C[i + mm] ^= F.mul(coef, B[i]);
    if (2 * L <= n) { L = n + 1 - L; B = T; bb = d; mm = 1; }
    else ++mm;
  }
  C.resize(L + 1, 0);
  return C;
}
// Erasures (repair pass). The syndromes S_j = sum_v e_v X_v^j may contain terms at known locators Y_1..Y_E
// whose values are not known. With Gamma(x) = prod_l (x + Y_l) = sum_i g_i x^i, the modified syndromes
// T_j = sum_i g_i S_(j+i), j < len(S) - E, no longer contain those terms (Gamma(Y_l) = 0); every other term
// keeps its locator and has its value multiplied by Gamma(X_v) != 0. Berlekamp-Massey on T then finds up to
// (len(S) - E) / 2 further locators. Returns T (empty if E >= len(S)).
static vector<u64> forney_syndromes(const GF &F, const vector<u64> &S, const vector<u64> &Y) {
  if (Y.size() >= S.size()) return {};
  vector<u64> g{1};   // Gamma, lowest coefficient first
  for (u64 y : Y) {
    g.push_back(0);
    for (size_t i = g.size() - 1; i > 0; --i) g[i] = g[i - 1] ^ F.mul(g[i], y);
    g[0] = F.mul(g[0], y);
  }
  vector<u64> T(S.size() - Y.size(), 0);
  for (size_t j = 0; j < T.size(); ++j)
    for (size_t i = 0; i < g.size(); ++i) T[j] ^= F.mul(g[i], S[j + i]);
  return T;
}
// the smallest t with P(Poisson(mean) > t) < tail
static int poisson_tail(double mean, double tail) {
  int t = 0;
  double term = exp(-mean), cdf = term;
  while (1 - cdf > tail && t < 100000) { ++t; term *= mean / t; cdf += term; }
  return t;
}

// ---------------------------------------------------------------------------------------------------
// 6. Result of one trial
// Fields marked "always 0" (or -1) are never set: they count things of a sketch-based message 2, which this
// protocol does not have, and are kept so that the per-trial line and the JSON keep their format.
struct Result {
  // ok: both parties end with the right answer. flagged: the protocol itself detects a failure (the run
  // would be repeated). silent: the result hashes agree but the answer is wrong (undetected failure).
  bool ok = false, flagged = false, silent = false;
  int fail_stage = 0;   // 1 msg-1 decode, 2 msg-2 decode, 3 ambiguity, 4 hidden search, 5 final mismatch only
  // msgs: messages sent (4, +2 per top-up); top1: top-ups of message 1; it1: BP iterations of message 1.
  // top2, it2: always 0.
  int msgs = 0, top1 = 0, top2 = 0, it1 = 0, it2 = 0;
  // l0: base rows of message 1. l2: bits of message 2 parts (a) and (b). namb: ambiguous buckets.
  // aseen: Alice's unique elements as counted from the decoded deltas. r1: second Gray bits that flipped
  // but were not variables at the start. nv1: variables of Bob's BP run. hidden, resid: always 0.
  long l0 = 0, l2 = 0, namb = 0, aseen = 0, hidden = 0, r1 = 0, resid = 0, nv1 = 0;
  // ext: second Gray bits added as variables; cold: cold restarts; cw1: calls of cw_fix; l3: bits of the
  // mismatch finder; mism: fingerprints where the presumed-common contents differ (hidden pairs and wrong
  // guesses; the finder's job); ntie: tie buckets in message 2 (b); nfound: fingerprints the finder
  // located; ge1: elimination finishes that succeeded. ext2, cw2: always 0.
  long ext = 0, cold = 0, ext2 = 0, cw2 = 0, cw1 = 0, l3 = 0, mism = 0, ntie = 0, nfound = 0, ge1 = 0;
  // [diag] unsatisfied rows / wrong variables after the first BP run (u1, w1) and after the first round of
  // finishing steps (u1f, w1f); u2, w2: always -1.
  long u1 = -1, w1 = -1, u1f = -1, w1f = -1, u2 = -1, w2 = -1;
  // Bits per message: b1 message 1, b2 message 2, b3 message 3, b4 message 4, btop all top-up requests and
  // rows; blist the ambiguous-bucket list (part of b2). ae_hat, be_hat: Bob's re-estimates of a and b.
  double b1 = 0, b2 = 0, b3 = 0, b4 = 0, btop = 0, blist = 0, secs = 0, ae_hat = 0, be_hat = 0;
  // Repair pass (option repair; all 0 without it). repaired: the second finder ran (+2 messages). nsusp:
  // buckets Alice could not read and had settled from scratch in messages 3/4. nbex: fingerprints Bob had
  // settled from scratch in messages 2/3. mism2: mismatched fingerprints the second finder had to locate.
  // b5, b6: bits of the two extra messages.
  int repaired = 0;
  long nsusp = 0, nbex = 0, mism2 = 0;
  double b5 = 0, b6 = 0;
  double bits() const { return b1 + b2 + b3 + b4 + btop + b5 + b6; }
};

// ---------------------------------------------------------------------------------------------------
// 7. One trial: build an instance, run all four messages, check the result
// Both parties live in this one function. Alice knows the elements with inA(i) and cA; Bob those with
// inB(i), cB, and what he decodes. Code that uses both (the truth vectors, the final scoring) is marked.
static Result run_trial(const Params &P, u64 seed) {
  auto t0 = chrono::steady_clock::now();
  Result R;
  Rng rng{seed};
  // ---------------- instance and fingerprints ----------------
  // element index i: [0, n) common, [n, n+a) only Alice's, [n+a, n+a+b) only Bob's; eid[i] its 64-bit id
  const long n = P.n, a = P.a, b = P.b, NA = n + a, NB = n + b, NT = n + a + b;
  vector<u64> eid(NT);
  if (!g_keys.empty()) eid = g_keys;
  else
    for (auto &x : eid) x = rng.next();
  auto inA = [&](long i) { return i < n + a; };
  auto inB = [&](long i) { return i < n || i >= n + a; };
  const long M = llround(P.c * (double)NA);   // fingerprint range
  // seeds of this trial: fps fingerprints, s1 matrix of message 1, hsalt salted hashes of messages 2-3.
  // s2_unused is drawn only so that the stream (and with it every result) stays the same.
  const u64 fps = rng.next(), s1 = rng.next(), s2_unused = rng.next(), hsalt = rng.next();
  vector<int> fpv(NT);                          // fingerprint of element i
  vector<unsigned char> cA(M, 0), cB(M, 0);     // counts per fingerprint (capped at 250)
  for (long i = 0; i < NT; ++i) {
    fpv[i] = (int)(((__uint128_t)mix64(eid[i] ^ fps) * (u64)M) >> 64);
    if (inA(i) && cA[fpv[i]] < 250) cA[fpv[i]]++;
    if (inB(i) && cB[fpv[i]] < 250) cB[fpv[i]]++;
  }
  // ---------------- estimates of the difference sizes ----------------
  // Alice's estimates (sizing only) and Bob's working values (priors; replaced by his re-estimate below).
  // fac_a, fac_b: her estimate divided by the true size.
  double fac_a = P.est * P.est_a, fac_b = P.est * P.est_b;
  if (P.est_a_abs > 0) fac_a = P.est_a_abs / max(1.0, (double)a);
  if (P.est_b_abs > 0) fac_b = P.est_b_abs / max(1.0, (double)b);
  if (P.est_sigma > 0) {
    Rng er{mix64(seed ^ 0x65737431ULL)};   // separate stream: the instance does not depend on est_sigma
    auto gauss = [&]() { const double u1 = max(1e-300, er.uni()), u2 = er.uni(); return sqrt(-2 * log(u1)) * cos(6.283185307179586 * u2); };
    fac_a *= exp(P.est_sigma * gauss());
    fac_b *= exp(P.est_sigma * gauss());
  }
  const double a_sized = max(0.5, a * fac_a), b_sized = max(0.5, b * fac_b);   // Alice's estimates of a, b
  double ae = a_sized, be = b_sized;   // the a, b that Bob's priors use (his re-estimate replaces them)
  const bool exact_est = (fac_a == 1.0 && fac_b == 1.0);
  // kbar0: mean column weight of kd0 (used by the re-estimate and the row error rate); kbar2 is unused
  double kbar0 = 0, kbar2 = 0;
  for (auto &p : P.kd0) kbar0 += p.first * p.second;
  for (auto &p : P.kd2) kbar2 += p.first * p.second;

  // ---------------- message 1 : A -> B ----------------
  double pU = min(0.45, ae / (double)M);   // prior of an "up" variable
  // model entropy of Bob's decoding problem for difference sizes (aa, bb): M*h2(a/M) for the "up" bits,
  // plus for "down" the occupancy o ~ Poisson(|B|/M) and h2(o*b/|B|) at each fingerprint. Alice uses |A| in
  // place of |B| for the occupancy (she does not know |B| yet); the difference is of relative order (a - b)/n.
  auto entropy1 = [&](double aa, double bb, double nb) {
    const double lam = nb / (double)M;
    double E0 = (double)M * h2(min(0.45, aa / (double)M)), po = exp(-lam);
    for (int o = 1; o <= 30; ++o) {
      po *= lam / o;
      E0 += (double)M * po * h2(min(0.45, o * bb / nb));
    }
    return E0;
  };
  // Length of message 1 (Alice's choice): eta0 times the entropy at her estimates
  R.l0 = exact_est && P.margin == 0 ? (long)ceil(P.eta0 * entropy1(ae, be, (double)NB))
                                    : (long)ceil(P.eta0 * entropy1(a_sized * (1 + P.margin), b_sized * (1 + P.margin), (double)NA));
  // Bob's variables: at every fingerprint v the "up" bit (v, o&1), and if he holds o > 0 elements there
  // also the "down" bit (v, 1-(o&1)), each with its prior (see the header). idx: column id 2v+j -> variable
  // number, -1 where the virtual bit is not a variable.
  Dec D1;
  D1.seed = s1; D1.kd = &P.kd0; D1.l0 = R.l0; D1.damp = (float)P.damp;
  vector<int> idx((size_t)2 * M, -1);
  for (long v = 0; v < M; ++v) {
    const int o = cB[v], up = o & 1;
    idx[2 * v + up] = (int)D1.vid.size();
    D1.vid.push_back((u64)(2 * v + up));
    D1.prior.push_back((float)log((1 - pU) / pU));
    if (o > 0) {
      const double pD = min(0.45, o * be / (double)NB);
      idx[2 * v + 1 - up] = (int)D1.vid.size();
      D1.vid.push_back((u64)(2 * v + 1 - up));
      D1.prior.push_back((float)log((1 - pD) / pD));
    }
  }
  D1.build();
  R.nv1 = D1.nv;
  // The virtual bits where Alice's and Bob's Gray codes differ (both parties' data). flips1: all of them;
  // truth1: the same per variable (stands in for the hash check); dropped: flipped bits that are not
  // variables, i.e. invisible to Bob's decoder (mostly the second Gray bit at an empty fingerprint).
  vector<char> truth1(D1.nv, 0);
  vector<u64> flips1, dropped;
  for (long v = 0; v < M; ++v) {
    if (cA[v] == cB[v]) continue;
    const int diff = gray(cA[v] & 3) ^ gray(cB[v] & 3);
    for (int bit = 0; bit < 2; ++bit)
      if ((diff >> bit) & 1) {
        const u64 id = (u64)(2 * v + bit);
        flips1.push_back(id);
        if (idx[id] >= 0) truth1[idx[id]] = 1;
        else dropped.push_back(id);
      }
  }
  R.r1 = (long)dropped.size();
  // Alice's sketch XOR Bob's sketch, computed directly as the sketch of the flipped bits (the same by
  // linearity). Called again after every top-up.
  auto set_syn = [&](Dec &D, const vector<u64> &ids) {
    D.syn.assign(D.G.l, 0);
    vector<int> rows;
    for (u64 id : ids) {
      D.item_rows(id, rows);
      for (int r : rows) D.syn[r] ^= 1;
    }
  };
  set_syn(D1, flips1);
  if (!exact_est && P.reest) {
    // ---- Bob re-estimates a and b from the syndrome and resets his priors ----
    // Bob's own estimate. Known exactly: a - b = |A| - |B|. The number F of flipped variables (~ a + b) follows
    // from the fraction z of odd syndrome rows: a row is odd with probability (1 - exp(-2 F kbar / l)) / 2.
    long ones = 0;
    for (long i = 0; i < D1.G.l; ++i) ones += D1.syn[i];
    const double z = min(0.49, (double)ones / (double)D1.G.l);
    const double F = -(double)D1.G.l * log(1 - 2 * z) / (2 * kbar0);
    const double dif = (double)NA - (double)NB;
    ae = max(0.5, 0.5 * (F + dif));
    be = max(0.5, 0.5 * (F - dif));
    R.ae_hat = ae; R.be_hat = be;
    if (P.verbose >= 2) fprintf(stderr, "  re-estimate: Alice sized for a %.0f b %.0f; Bob: a %.1f b %.1f (true %ld %ld), l0 %ld\n", a_sized, b_sized, ae, be, a, b, R.l0);
    pU = min(0.45, ae / (double)M);
    for (long j = 0; j < D1.nv; ++j) {
      const long v = (long)(D1.vid[j] >> 1);
      const int o = cB[v], up = o & 1;
      const double p = ((int)(D1.vid[j] & 1) == up) ? pU : min(0.45, o * be / (double)NB);
      D1.prior[j] = (float)log((1 - p) / p);
    }
    D1.reset();
    D1.totv = D1.prior;
  }
  {
    // Row error rate for BP: the expected number a^2/(2M) of empty fingerprints that two elements of A\B
    // share flip a second Gray bit that is not a variable, and each such column touches kbar0 rows; as a
    // share of all rows that is the chance that a row carries such unexplained noise.
    const double eps = max(P.eps_min, (ae * ae / (2.0 * M)) * kbar0 / (double)R.l0);
    D1.cscale = (float)(1 - 2 * eps);
  }
  // Cost of message 1: one bit per row, |A| (32 bits), hash of her Gray vector (64 bits with the
  // elimination finish, whose candidate lists are long; else 32), 16-bit header.
  R.b1 = (double)R.l0 + 32 + (P.ge ? 64 : 32) + 16;   // rows, |A|, hash of her Gray vector, header
  R.msgs = 1;
  // ---- decode loop of message 1: one pass per attempt; a failed attempt asks for a top-up ----
  vector<long> matched;   // empty fingerprints whose second Gray bit flipped (two elements of A\B on one value)
  bool m1ok = false, extended = false;   // m1ok: decode verified; extended: second Gray bits were added (not read)
  unordered_set<u64> ext_set;   // second Gray bits already added as variables
  for (;;) {
    D1.run(P.iters, P.giveup);
    auto wrong1 = [&]() { long w = 0; for (long j = 0; j < D1.nv; ++j) w += (D1.hard[j] != truth1[j]); return w; };
    if (R.u1 < 0) { R.u1 = D1.unsat; R.w1 = wrong1(); }
    if (P.verbose >= 3 && D1.unsat > 0) {   // diagnosis only (uses the truth)
      // how large is the uncertain set, and how many confident errors are outside it?
      const float Ts[6] = {2, 4, 7, 10, 15, 25};
      long nu[6] = {0, 0, 0, 0, 0, 0}, wout[6] = {0, 0, 0, 0, 0, 0}, tot1 = 0;
      for (long j = 0; j < D1.nv; ++j) {
        tot1 += truth1[j];
        for (int t = 0; t < 6; ++t) {
          if (fabsf(D1.totv[j]) < Ts[t]) nu[t]++;
          else if (D1.hard[j] != truth1[j]) wout[t]++;
        }
      }
      fprintf(stderr, "  stall: unsat %ld wrong %ld flips %ld iters %d |", D1.unsat, wrong1(), tot1, D1.iters);
      for (int t = 0; t < 6; ++t) fprintf(stderr, " T=%g: U %ld, wrong outside %ld;", Ts[t], nu[t], wout[t]);
      fprintf(stderr, "\n");
    }
    // Two elements of A-minus-B on one EMPTY fingerprint value flip both Gray bits of that value. The
    // second bit is not a variable of the graph (prior ~ (a/M)^2), so its column acts as noise. It can
    // only occur where the first bit was decoded as flipped: add exactly those second bits as variables.
    // This is done after every attempt, not only the first: after a complete stall the decisions are
    // garbage, the right bit is not added, and only a later attempt can add it.
    // Returns false when there is nothing new to add. Keeps truth1 / dropped in step (simulation only).
    auto extend_pass = [&]() -> bool {
      vector<u64> ids;
      for (long j = 0; j < D1.nv; ++j)
        if (D1.hard[j] && (D1.vid[j] & 1) == 0 && cB[D1.vid[j] >> 1] == 0 && !ext_set.count(D1.vid[j] | 1)) ids.push_back(D1.vid[j] | 1);
      if (ids.empty()) return false;
      for (u64 id : ids) ext_set.insert(id);
      D1.add_vars(ids, (float)log((1 - pU) / pU));
      for (u64 id : ids) {
        auto it = find(dropped.begin(), dropped.end(), id);
        truth1.push_back(it != dropped.end());
        if (it != dropped.end()) dropped.erase(it);
      }
      extended = true;
      R.ext += (long)ids.size();
      return true;
    };
    // Up to three rounds of "extend, continue BP"; then, if still unsatisfied, one cold restart with the
    // same rounds.
    if (P.extend) {
      for (int pass = 0; pass < 3 && D1.unsat > 0; ++pass) {
        if (!extend_pass()) break;
        D1.run(P.iters, P.giveup);
      }
      if (D1.unsat > 0 && (P.extend >= 2 || (R.top1 > 0 && P.cold_retry))) {
        // restart from the priors (after a top-up the continuation starts from the failed attempt's messages)
        D1.reset();
        D1.run(P.iters, P.giveup);
        R.cold++;
        for (int pass = 0; pass < 3 && D1.unsat > 0; ++pass) {
          if (!extend_pass()) break;
          D1.run(P.iters, P.giveup);
        }
      }
    }
    // Finishing steps for small leftovers (all in Dec; each picks with the hash, simulated by the truth).
    // The elimination finish needs every flipped bit to be a variable (dropped empty).
    if (D1.unsat > 0 && D1.unsat <= P.fin_maxu) D1.finish(truth1, P);
    if (D1.unsat > 0) D1.repair_subset(truth1, P);
    if (D1.unsat > 0 && P.ge && D1.unsat <= P.ge_maxunsat && dropped.empty() && D1.ge_finish(truth1, P, seed)) R.ge1++;
    if (R.u1f < 0) { R.u1f = D1.unsat; R.w1f = wrong1(); }
    matched.clear();
    if (D1.unsat > 0 && D1.unsat <= P.resid_max) {
      // Residual matching. leftover rows: look for dropped variables (empty v, bit 1) whose whole column is
      // unsatisfied; each such column explains its rows. Uses only the syndrome (no truth).
      vector<char> uf(D1.G.l, 0);
      for (long i = 0; i < D1.G.l; ++i) uf[i] = (D1.hs[i] != D1.syn[i]);
      long left = D1.unsat;
      vector<int> rows;
      for (long v = 0; v < M && left > 0; ++v) {
        if (cB[v] != 0) continue;
        D1.item_rows((u64)(2 * v + 1), rows);
        if (rows.size() < 2) continue;
        bool all = true;
        for (int r : rows) if (!uf[r]) { all = false; break; }
        if (!all) continue;
        for (int r : rows) uf[r] = 0;
        left -= (long)rows.size();
        matched.push_back(v);
      }
      if (left == 0) D1.unsat = 0;   // every leftover row explained
    }
    if (P.verbose >= 2) fprintf(stderr, "  attempt %d: rows %ld (%.3f x entropy at the true sizes) unsat %ld wrong %ld dropped %zu matched %zu\n", R.top1, D1.G.l,
                                (double)D1.G.l / entropy1((double)a, (double)b, (double)NB), D1.unsat, wrong1(), dropped.size(), matched.size());
    // ---- check against the hash of Alice's Gray vector (simulated: compare with the truth) ----
    // All rows satisfied but the answer wrong: try the low-weight codewords first.
    bool same = (D1.unsat == 0);
    if (same && matched.empty()) {
      bool eq = true;
      for (long j = 0; j < D1.nv && eq; ++j) eq = (D1.hard[j] == truth1[j]);
      if (!eq) { D1.cw_fix(truth1); R.cw1++; }
    }
    // the decode is right if every variable is right and the residual matching found exactly the dropped bits
    if (same) {
      for (long j = 0; j < D1.nv && same; ++j) same = (D1.hard[j] == truth1[j]);
      if (same) {
        vector<u64> m2;
        for (long v : matched) m2.push_back((u64)(2 * v + 1));
        sort(m2.begin(), m2.end());
        vector<u64> d2 = dropped;
        sort(d2.begin(), d2.end());
        same = (m2 == d2);
      }
    }
    m1ok = same;   // = the hash of Alice's Gray vector matches
    if (m1ok || R.top1 >= P.topup_max) break;
    // ---- top-up: Bob asks for `add` more rows; Alice sends them (+2 messages) ----
    long add = (long)ceil(P.topup * pow(P.topup_grow, (double)R.top1) * (double)R.l0);   // 3 %, then growing
    bool big = false;
    if (!exact_est && P.reest && R.top1 == 0) {
      // Bob knows a and b well by now: ask for what the code needs at his estimate
      const double h1 = entropy1(ae, be, (double)NB);
      const double eta_b = (P.eta_top > 0 ? P.eta_top : P.eta0);
      const double shortfall = eta_b * h1 / (double)D1.G.l - 1.0;
      const double need = (eta_b + P.top_slope * max(0.0, shortfall - P.top_dead)) * h1;
      const long want = (long)ceil(need) - D1.G.l;
      if (want > add) { add = want; big = true; }
    }
    // A block gives an element at most one new row (probability k * block / l0), so a large request is sent
    // as several blocks in one message; otherwise the heavy columns would be under-represented in it.
    const long chunk = max<long>(1, (long)ceil(P.topup * (double)R.l0));
    for (long left = add; left > 0; left -= chunk) D1.add_block(min(left, chunk));
    set_syn(D1, flips1);
    if (big) D1.reset();   // the first attempt was far below the threshold: its messages are worth nothing
    R.top1++;
    R.btop += (double)add + 16 + 16;   // the rows, plus 16 bits each for the request and the reply header
    R.msgs += 2;
  }
  R.it1 = D1.iters;
  // message 1 not decoded after topup_max top-ups: the run is flagged. stage <= 1 [diag]: stop here.
  if (!m1ok) { R.flagged = true; R.fail_stage = 1; R.secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count(); return R; }
  if (P.stage <= 1) { R.ok = true; R.secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count(); return R; }

  // ---------------- Bob interprets delta ----------------
  // From the decoded virtual bits Bob gets, at every fingerprint where something flipped, Alice's count
  // mod 4 and from it delta = cB - cA: +1 / +2 (that many of his elements there are unique), -1 / -2
  // (she holds that many he lacks). A difference of 2 mod 4 is read as +2 when he holds two or more
  // there, else -2; if that guess is wrong the mismatch finder repairs it.
  // A fingerprint with delta > 0 where he holds exactly delta elements: all of them are unique. Where he
  // holds more than delta, he cannot tell which: an AMBIGUOUS bucket, listed in message 2 and settled
  // in message 3.
  unordered_map<long, int> flips_at;   // fingerprint v -> flipped virtual bits there (bit j = bit (v,j))
  for (long j = 0; j < D1.nv; ++j)
    if (D1.hard[j]) flips_at[(long)(D1.vid[j] >> 1)] |= 1 << (int)(D1.vid[j] & 1);
  for (long v : matched) flips_at[v] |= 2;
  { Dec tmp; swap(tmp, D1); }   // free the big decoder
  vector<int>().swap(idx);
  vector<char> bmark(M, 0);        // 1: delta>0 bucket (Bob needs its elements), 2: listed ambiguous bucket
  unordered_map<long, int> delta_at;   // v -> decoded delta = count_B - count_A
  long aseen = 0;   // Alice's unique elements, counted from the negative deltas
  for (auto &kv : flips_at) {
    const long v = kv.first;
    const int o = cB[v];
    const int cAm = ungray(gray(o & 3) ^ kv.second);   // Alice's count mod 4
    const int dm = (o - cAm) & 3;                      // delta mod 4
    int delta = dm == 1 ? 1 : dm == 3 ? -1 : dm == 2 ? (o >= 2 ? 2 : -2) : 0;
    if (P.repair && dm == 1 && o == 0) delta = -3;   // he holds nothing there, so she holds three, all unique
    if (delta > 0 && o < delta) delta = 0;   // inconsistent; left to the final checks
    if (delta == 0) continue;
    delta_at[v] = delta;
    if (delta > 0) bmark[v] = 1;
    else aseen += -delta;
  }
  R.aseen = aseen;
  // bob_at: Bob's elements at each delta > 0 fingerprint; alice_at: Alice's elements at each ambiguous
  // fingerprint (filled in message 2, used in message 3)
  unordered_map<long, vector<int>> bob_at, alice_at;
  for (long i = 0; i < NT; ++i)
    if (inB(i) && bmark[fpv[i]]) bob_at[fpv[i]].push_back((int)i);
  // bstate: 0 presumed common (in msg 2), 1 determined unique, 2 ambiguous (left out), 3 resolved unique,
  //         4 resolved common, 5 unique found through the mismatch finder
  vector<char> bstate(NT, 0);
  vector<long> amb;
  for (auto &kv : delta_at) {
    if (kv.second <= 0) continue;
    auto &els = bob_at[kv.first];
    if ((int)els.size() == kv.second) for (int i : els) bstate[i] = 1;
    else { amb.push_back(kv.first); bmark[kv.first] = 2; for (int i : els) bstate[i] = 2; }
  }
  sort(amb.begin(), amb.end());
  R.namb = (long)amb.size();

  // ---------------- message 2 : B -> A ----------------
  // No sketch. After message 1 Bob knows Alice's fingerprint counts exactly (count_A = count_B - delta), so
  // he knows the list of fingerprint values she occupies. He names the values where she holds elements he
  // lacks (delta < 0) as a subset of that list, entropy coded. At a named value where she holds one element,
  // that element is unique. Where she holds several he adds how many of them are common; all those buckets
  // share ONE dense syndrome (XOR of a pseudo-random word per common element there) from which Alice solves
  // for the common ones: unknowns x_e, r syndrome equations, one parity equation per bucket, r = unknowns -
  // buckets + 24.
  // A "hidden pair" (an element of B-minus-A and one of A-minus-B with the same fingerprint: the counts
  // agree, message 1 cannot see it) is not named. Both parties then still believe their element is common;
  // the mismatch finder below locates such fingerprints.
  (void)kbar2;
  (void)s2_unused;
  vector<signed char> delta_of(M, 0);   // delta_at as a dense array (0 where nothing flipped)
  for (auto &kv : delta_at) delta_of[kv.first] = (signed char)kv.second;
  const GF F = GF::make(M);             // the field of the mismatch finder (d) and of the checks of the repair pass
  bool m2_bad = false;                  // message 2 cannot be read consistently: the run is flagged (fail_stage 2)
  // ---- repair: count check ----
  // Everything in message 2 is coded relative to Alice's counts as Bob believes them (count_B - delta). A
  // delta read wrongly (three or four unique elements on one fingerprint, or two of Alice's read as two of
  // Bob's) makes that picture wrong at that fingerprint. Bob adds 2*tcnt syndromes S_j = sum_v c(v) X_v^j of
  // the counts he believes; Alice subtracts the same sums of her true counts and locates the fingerprints
  // where the two differ (the value she gets there is believed XOR true, so she also learns what he
  // believes and can read the rest of the message). Those fingerprints are SUSPECTS: nothing else in
  // message 2 is used there, and they are settled from scratch in messages 3 and 4 like the fingerprints the
  // finder locates. tcnt is sized from the expected number of wrong counts (Bob's estimates): three or four
  // unique elements of one party on one fingerprint, and two of Alice's where two or more common ones sit.
  // Rule that goes with it: a named fingerprint where Alice holds four or more elements (as Bob believes)
  // is not read either and is settled from scratch. Three unique elements of Bob's on one fingerprint look
  // to him like one of Alice's there (+3 = -1 mod 4) and always fall under this rule, so his elements there
  // never enter the tie syndromes of (b). Both parties know these fingerprints (suspect type 2).
  vector<char> susp;       // 0 no; 1 suspect only Alice knows of (count check, failed tie group); 2 by the rule
  vector<long> suspv;      // the suspects
  auto add_suspect = [&](long v, char type) { if (!susp[v]) { susp[v] = type; suspv.push_back(v); } };
  int tcnt = 0;
  double cnt_bits = 0;
  if (P.repair) {
    susp.assign(M, 0);
    const double Md = (double)M, mu = max(0.0, (double)NB - be) / Md;   // mu: common elements per fingerprint
    const double lam = (ae * ae * ae + be * be * be) / (6 * Md * Md) + (pow(ae, 4) + pow(be, 4)) / (24 * Md * Md * Md)
                       + ae * ae / (2 * Md) * (1 - exp(-mu) * (1 + mu));
    tcnt = max(1, poisson_tail(lam, P.ftail));
    cnt_bits = 2.0 * tcnt * F.m + 8;
    vector<u64> S((size_t)2 * tcnt, 0);
    long nwrong = 0;
    for (long v = 0; v < M; ++v) {
      const int believed = (int)cB[v] - (int)delta_of[v];
      if (believed == (int)cA[v]) continue;
      ++nwrong;
      const u64 X = (u64)v + 1;
      u64 pw = (u64)(believed ^ (int)cA[v]);
      for (int j = 0; j < 2 * tcnt; ++j) { S[j] ^= pw; pw = F.mul(pw, X); }
    }
    if (nwrong) {
      const vector<u64> C = berlekamp_massey(F, S);
      const int L = (int)C.size() - 1;
      if (L <= tcnt) {   // roots among all fingerprints: he may believe she holds something where she holds nothing
#pragma omp parallel for schedule(static) num_threads(g_omp)
        for (long v = 0; v < M; ++v) {
          const u64 X = (u64)v + 1;
          u64 r = C[0];
          for (int k = 1; k <= L; ++k) r = F.mul(r, X) ^ C[k];
          if (r == 0) {
#pragma omp critical
            add_suspect(v, delta_of[v] < 0 && (int)cB[v] - (int)delta_of[v] >= 4 ? 2 : 1);
          }
        }
        sort(suspv.begin(), suspv.end());
      }
      if (L > tcnt || (long)suspv.size() != L || L != nwrong) m2_bad = true;   // more wrong counts than the check was sized for
      if (P.verbose >= 2) fprintf(stderr, "  count check: wrong counts %ld, locator degree %d (t = %d), located %zu\n", nwrong, L, tcnt, suspv.size());
    }
  }
  // ---- (a) designation: the delta < 0 fingerprints as a subset of the ones Alice occupies ----
  long naoccB = 0, kneg = 0;   // Bob's view: values Alice occupies / values he names
  for (long v = 0; v < M; ++v) {
    const int ca = (int)cB[v] - (int)delta_of[v];
    if (ca >= 1) { ++naoccB; kneg += (delta_of[v] < 0); }
  }
  const double desig_bits = lchoose((double)naoccB, (double)kneg) / log(2.0) + 16;   // ideal coder + 16 bits
  unordered_map<long, vector<int>> bNeg;   // Bob's elements at the named values (common, as far as he knows)
  for (long i = 0; i < NT; ++i)
    if (inB(i) && delta_of[fpv[i]] < 0) bNeg[fpv[i]].push_back((int)i);
  // ---- Alice reads the designation, bucket by bucket (ordA: her elements sorted by fingerprint) ----
  // One element at a named fingerprint: unique. m >= 2 elements: Bob sends o = cB[v], the number of common
  // ones; o = 0 means all are unique, otherwise it is a TIE bucket, solved by (b) below.
  vector<int> ordA(NA);
  for (long i = 0; i < NA; ++i) ordA[i] = (int)i;
  sort(ordA.begin(), ordA.end(), [&](int x, int y) { return fpv[x] != fpv[y] ? fpv[x] < fpv[y] : x < y; });
  vector<char> ua(NT, 0);         // Alice's decision: unique to her
  vector<vector<int>> tie_els;    // Alice's elements at a named value where she holds several and some are common
  vector<int> tie_o;              // ... the number of common ones there (sent by Bob)
  vector<long> tie_v;             // ... and its fingerprint
  double tie_bits = 0;            // cost of part (b)
  long nun = 0;                   // unknowns of the tie system (Alice's elements in tie buckets)
  auto dbg_bucket = [&](const char *what, long v) {   // [diag] print what is really at fingerprint v
    if (P.verbose < 2) return;
    long na = 0, nat = 0, nb = 0, nbt = 0;
    for (long i = 0; i < NT; ++i) {
      if (fpv[i] != v) continue;
      if (inA(i)) { ++na; nat += !inB(i); }
      if (inB(i)) { ++nb; nbt += !inA(i); }
    }
    fprintf(stderr, "  %s: v %ld | Alice holds %ld (truly unique %ld) | Bob holds %ld (truly unique %ld) | decoded delta %d\n",
            what, v, na, nat, nb, nbt, (int)delta_of[v]);
  };
  for (long g0 = 0; g0 < NA;) {
    long g1 = g0;
    const long v = fpv[ordA[g0]];
    while (g1 < NA && fpv[ordA[g1]] == v) ++g1;
    const int m = (int)(g1 - g0);
    if (bmark[v] == 2) for (long g = g0; g < g1; ++g) alice_at[v].push_back(ordA[g]);
    if (P.repair && delta_of[v] < 0 && m >= 4) add_suspect(v, 2);   // the rule
    if (P.repair && susp[v]) { g0 = g1; continue; }   // a suspect: settled from scratch, nothing is read here
    if (delta_of[v] < 0) {
      if (m == 1) ua[ordA[g0]] = 1;
      else {
        const int o = (int)cB[v];
        tie_bits += log2((double)m);   // the number of common ones, 0..m-1
        if (o == 0) for (long g = g0; g < g1; ++g) ua[ordA[g]] = 1;
        else if (o >= m) { m2_bad = true; dbg_bucket("message 2, inconsistent counts", v); }   // (cannot happen after a verified message 1)
        else {
          tie_els.emplace_back(ordA.begin() + g0, ordA.begin() + g1);
          tie_o.push_back(o);
          tie_v.push_back(v);
          nun += m;
        }
      }
    }
    g0 = g1;
  }
  // ---- (b) ties: one dense GF(2) syndrome over all tie buckets, solved by Alice ----
  // Bob sends r bits: the XOR of a pseudo-random r-bit word per element of his at those fingerprints (all
  // common, as far as he knows). Alice's unknowns x_e (1 = common) satisfy those r equations plus, per
  // bucket, "the number of common ones is o" mod 2. The 24 extra bits make a second solution unlikely.
  // She enumerates the solutions over the free columns (at most 2^12) and keeps the ones whose bucket
  // weights are exactly o; exactly one must remain. T buckets, NU unknowns, NE equations, CW words per row.
  // repair: the tie buckets are spread over G such syndromes by a hash of the fingerprint (one per 48 tie
  // buckets unless tie_groups is given), each with its own tie_red extra bits. A bucket that cannot be solved
  // (one of Bob's elements there is not Alice's) then spoils one group only; the buckets of that group
  // become suspects.
  const int tieG = P.tie_groups > 0 ? P.tie_groups : P.repair ? max(1, (int)((tie_els.size() + 24) / 48)) : 1;
  vector<vector<int>> tie_grp(tieG);   // group -> its tie buckets
  for (int t = 0; t < (int)tie_els.size(); ++t)
    tie_grp[tieG == 1 ? 0 : (int)(mix64((u64)tie_v[t] ^ mix64(hsalt ^ 0x8888)) % (u64)tieG)].push_back(t);
  for (int gi = 0; gi < tieG; ++gi) {
    const vector<int> &gt = tie_grp[gi];
    if (gt.empty()) continue;
    const int T = (int)gt.size();
    int NU = 0;
    for (int t : gt) NU += (int)tie_els[t].size();
    const int r = NU - T + P.tie_red;
    tie_bits += r;
    const int W = (r + 63) / 64;
    const u64 ts = mix64(hsalt ^ 0x7777);
    auto word = [&](long i, int w) { return mix64(eid[i] ^ mix64(ts + (u64)w)); };
    vector<u64> tsyn(W, 0);   // Bob: XOR over his elements at those values
    for (int t = 0; t < T; ++t)
      for (int i : bNeg[tie_v[gt[t]]]) for (int w = 0; w < W; ++w) tsyn[w] ^= word(i, w);
    // Alice: x_e = 1 if element e is common. Equations: r syndrome bits, then one parity per bucket.
    const int NE = r + T, CW = (NU + 1 + 63) / 64;
    vector<vector<u64>> A(NE, vector<u64>(CW, 0));
    auto getb = [&](const vector<u64> &rw, int c) { return (int)((rw[c >> 6] >> (c & 63)) & 1); };
    auto setb = [&](vector<u64> &rw, int c) { rw[c >> 6] |= (u64)1 << (c & 63); };
    vector<int> uel(NU), utie(NU);   // unknown number -> Alice's element, -> its tie bucket (index in gt)
    int u = 0;
    for (int t = 0; t < T; ++t) {
      for (int i : tie_els[gt[t]]) {
        uel[u] = i; utie[u] = t;
        for (int w = 0; w < W; ++w) {
          const u64 x = word(i, w);
          for (int q = w * 64; q < min(r, (w + 1) * 64); ++q) if ((x >> (q & 63)) & 1) setb(A[q], u);
        }
        setb(A[r + t], u);
        ++u;
      }
      if (tie_o[gt[t]] & 1) setb(A[r + t], NU);
    }
    for (int q = 0; q < r; ++q) if ((tsyn[q >> 6] >> (q & 63)) & 1) setb(A[q], NU);
    // Gauss-Jordan elimination; piv[c] = row of column c's pivot, -1 for a free column
    vector<int> piv(NU, -1);
    int row = 0;
    for (int c = 0; c < NU && row < NE; ++c) {
      int p = -1;
      for (int i = row; i < NE; ++i) if (getb(A[i], c)) { p = i; break; }
      if (p < 0) continue;
      swap(A[p], A[row]);
      for (int i = 0; i < NE; ++i)
        if (i != row && getb(A[i], c))
          for (int w = 0; w < CW; ++w) A[i][w] ^= A[row][w];
      piv[c] = row++;
    }
    bool consistent = true;
    for (int i = row; i < NE; ++i) if (getb(A[i], NU)) consistent = false;
    vector<int> freev;
    for (int c = 0; c < NU; ++c) if (piv[c] < 0) freev.push_back(c);
    vector<char> best;
    int nsol = 0;
    if (consistent && freev.size() <= 12) {
      for (u64 mask = 0; mask < ((u64)1 << freev.size()); ++mask) {
        vector<char> x(NU, 0);
        for (size_t f = 0; f < freev.size(); ++f) x[freev[f]] = (char)((mask >> f) & 1);
        for (int c = 0; c < NU; ++c) {
          if (piv[c] < 0) continue;
          int val = getb(A[piv[c]], NU);
          for (int f : freev) if (x[f] && getb(A[piv[c]], f)) val ^= 1;
          x[c] = (char)val;
        }
        vector<int> wt(T, 0);
        for (int c = 0; c < NU; ++c) wt[utie[c]] += x[c];
        bool okw = true;
        for (int t = 0; t < T && okw; ++t) okw = (wt[t] == tie_o[gt[t]]);
        if (okw && ++nsol == 1) best = x;
      }
    }
    if (nsol == 1) { for (int c = 0; c < NU; ++c) if (!best[c]) ua[uel[c]] = 1; }
    else {
      // e.g. one of Bob's elements there is not Alice's (three unique elements in one bucket)
      if (P.repair) for (int t : gt) add_suspect(tie_v[t], 1);
      else m2_bad = true;
      if (P.verbose >= 2) {
        fprintf(stderr, "  message 2, tie syndrome: %d solutions (consistent %d, free %zu, buckets %d, unknowns %d)\n", nsol, (int)consistent, freev.size(), T, NU);
        for (int t : gt) {   // the buckets where Bob's presumed-common elements are not all Alice's
          bool bad = false;
          for (int i : bNeg[tie_v[t]]) bad |= !inA(i);
          if (bad) dbg_bucket("tie bucket with an element of Bob's that Alice lacks", tie_v[t]);
        }
      }
    }
  }
  R.ntie = (long)tie_els.size();
  // ---- (c) list of ambiguous buckets (named among Alice's occupied values, which Bob knows) + salts (below)
  double list_bits = 16 + lchoose((double)naoccB, (double)amb.size()) / log(2.0);
  const double naocc = (double)naoccB;
  // ---- (d) size of the mismatch finder ----
  // 2*ft syndromes over GF(2^m); ft = the smallest t with P(more than t hidden pairs) < ftail, where the
  // number of hidden pairs is Poisson with mean ehid = a*b/M (Bob's estimates)
  const double ehid = ae * be / (double)M;
  int ft = 0;
  {
    double term = exp(-ehid), cdf = term;
    while (1 - cdf > P.ftail && ft < 100000) { ++ft; term *= ehid / ft; cdf += term; }
    ft = max(1, ft + P.fextra);
  }
  // repair: Alice cannot use the finder at a suspect of type 1 (Bob's sums contain it, hers do not match
  // there), and every such suspect costs one syndrome. Room is added for tcnt wrong counts. The buckets
  // of a failed tie group have to fit into the margin that ftail leaves; if they do not, the finder
  // locates nothing and the second finder takes over.
  if (P.repair) ft += (tcnt + 1) / 2;
  const long l3 = (long)2 * ft * F.m;
  R.l3 = l3;
  // ---- cost of message 2: (a) + (b) + finder (d) + a fixed 96 bits (32 + 16 + 32 + 16: counts and
  // headers, not itemised further) + list (c); the salts of (c) are added below, in message 3's block ----
  R.l2 = (long)ceil(desig_bits + tie_bits);
  R.b2 = desig_bits + tie_bits + (double)l3 + 32 + 16 + 32 + 16 + list_bits;
  if (P.repair) R.b2 += cnt_bits;   // the count check
  R.blist = list_bits;
  R.msgs++;
  if (m2_bad) { R.flagged = true; R.fail_stage = 2; R.secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count(); return R; }

  // ---------------- mismatch finder: hidden pairs (sent in message 2, answered in messages 3 and 4) ----------------
  // mismatch finder (part of message 2): Reed-Solomon syndromes of the per-fingerprint content hash.
  // For a fingerprint v let G(v) = XOR of an m-bit hash g(e) over the party's presumed-common elements with
  // that fingerprint, and X_v = v + 1 as an element of GF(2^m). Bob sends S_j = sum_v G_B(v) X_v^j, j < 2t.
  // Alice subtracts her own sums: D_j = sum over the mismatched fingerprints of Delta_v X_v^j, the syndromes
  // of a code with one unknown location per hidden pair. Berlekamp-Massey gives the locator polynomial, and
  // she finds its roots among the fingerprints she occupies. Exact for up to t mismatches; 2*t*m bits.
  // Presumed common: for Alice, her elements outside the listed ambiguous buckets that she did not mark
  // unique; for Bob, bstate 0. Because the syndromes are linear, the simulator builds D_j directly from
  // content_diff = G_A(v) XOR G_B(v) instead of computing both sides' syndromes and subtracting.
  const u64 gs = mix64(hsalt ^ 0x4444);
  auto gm = [&](long i) { return mix64(eid[i] ^ gs) & F.mask(); };   // g(e), the m-bit content hash
  // repair: the suspects of type 2 are left out of the sums by both parties. Those of type 1 are in Bob's
  // sums; Alice removes them as erasures (forney_syndromes), which costs one syndrome each.
  vector<long> foundv;        // fingerprints Alice located
  bool hid_fail = false;      // the finder failed (fail_stage 4 if the run fails)
  double fnd_bits3 = 0, fnd_bits4 = 0;   // bits for the located fingerprints in messages 3 and 4
  {
    unordered_map<long, u64> content_diff;
    for (long i = 0; i < NT; ++i) {
      if (P.repair && susp[fpv[i]] == 2) continue;
      const bool ia = inA(i) && bmark[fpv[i]] != 2 && !ua[i];
      const bool ib = inB(i) && bstate[i] == 0;
      if (ia != ib) content_diff[fpv[i]] ^= gm(i);
    }
    long nmis = 0;   // mismatched fingerprints the finder has to locate (the suspects are not among them)
    vector<u64> S((size_t)2 * ft, 0);
    for (auto &kv : content_diff)
      if (kv.second) {
        if (!(P.repair && susp[kv.first])) ++nmis;
        const u64 X = (u64)kv.first + 1;
        u64 pw = kv.second;
        for (int j = 0; j < 2 * ft; ++j) { S[j] ^= pw; pw = F.mul(pw, X); }
      }
    R.mism = nmis;
    int cap = ft;    // mismatches the syndromes can locate
    if (P.repair) {
      vector<u64> Y;
      for (long v : suspv) if (susp[v] == 1) Y.push_back((u64)v + 1);
      if (!Y.empty()) { S = forney_syndromes(F, S, Y); cap = (int)S.size() / 2; }
      if (S.empty()) hid_fail = true;   // more suspects than syndromes
    }
    bool any = false;
    for (u64 x : S) any |= (x != 0);
    if (any) {
      const vector<u64> C = berlekamp_massey(F, S);
      const int L = (int)C.size() - 1;
      if (L > cap) hid_fail = true;   // more mismatches than the finder was sized for (Alice sees it)
      else {
        for (long g0 = 0; g0 < NA;) {   // the fingerprints Alice occupies: X_v is a root of sum_i C_i X^(L-i)
          const long v = fpv[ordA[g0]];
          while (g0 < NA && fpv[ordA[g0]] == v) ++g0;
          const u64 X = (u64)v + 1;
          u64 r = C[0];
          for (int k = 1; k <= L; ++k) r = F.mul(r, X) ^ C[k];
          if (r == 0) foundv.push_back(v);
        }
        if ((int)foundv.size() != L) hid_fail = true;   // the locator does not split over her fingerprints (she sees it)
      }
      if (P.repair && hid_fail) foundv.clear();   // nothing is located; the second finder takes over (below)
      // Each found fingerprint is settled from scratch: Alice sends a 32-bit hash of EVERY element she holds
      // there (message 3). Bob compares with every element he holds there, whatever he decided before: an
      // element of his whose hash is missing is unique to him, the others are common; in message 4 he marks
      // which of hers have no partner (one bit per element, at least 8 bits).
      // (This also repairs the one wrong guess message 1 allows: a count difference of 2 mod 4 is read as
      // "two of Bob's elements are unique" when he holds two or more there, although it can be two elements
      // of Alice's. The content hashes then disagree at that fingerprint and it shows up here.)
      vector<char> is_found(M, 0);
      for (long v : foundv) is_found[v] = 1;
      unordered_map<long, vector<int>> alice_els, bob_els;
      for (long i = 0; i < NT; ++i) {
        if (!is_found[fpv[i]]) continue;
        if (inA(i)) alice_els[fpv[i]].push_back((int)i);
        if (inB(i)) bob_els[fpv[i]].push_back((int)i);
      }
      // Simulated: the 32-bit hash comparison is replaced by the true membership (inA / inB). ntrue counts
      // located fingerprints that are true mismatches; a difference from nmis is a simulator-side check.
      long ntrue = 0;
      for (long v : foundv) {
        for (int i : alice_els[v]) ua[i] = !inB(i);
        for (int i : bob_els[v]) bstate[i] = inA(i) ? 0 : 5;
        fnd_bits3 += 32.0 * (double)alice_els[v].size();
        fnd_bits4 += max(8.0, (double)alice_els[v].size());
        auto it = content_diff.find(v);
        ntrue += (it != content_diff.end() && it->second != 0);
      }
      R.nfound = (long)foundv.size();
      if (ntrue != nmis) hid_fail = true;
      if (P.verbose >= 2) fprintf(stderr, "  finder: mismatches %ld, locator degree %d (t = %d, m = %d), found %ld, true %ld\n", nmis, L, ft, F.m, (long)foundv.size(), ntrue);
      if (P.verbose >= 2 && hid_fail) {   // [diag] which mismatched fingerprints were not located, and what is there
        for (auto &kv : content_diff) {
          if (!kv.second) continue;
          const long v = kv.first;
          if (is_found[v]) continue;
          long na = 0, nau = 0, nat = 0, nb = 0, nb0 = 0, nbt = 0;
          for (long i = 0; i < NT; ++i) {
            if (fpv[i] != v) continue;
            if (inA(i)) { ++na; nau += ua[i]; nat += !inB(i); }
            if (inB(i)) { ++nb; nb0 += (bstate[i] == 0); nbt += !inA(i); }
          }
          fprintf(stderr, "  not located: v %ld | Alice holds %ld (marked unique %ld, truly unique %ld) | Bob holds %ld (presumed common %ld, truly unique %ld) | decoded delta %d bmark %d\n",
                  v, na, nau, nat, nb, nb0, nbt, (int)delta_of[v], (int)bmark[v]);
        }
      }
    }
  }

  // ---- repair: the suspects are settled from scratch, like the located fingerprints ----
  // Alice sends a 32-bit hash of every element she holds there (message 3; a type 1 suspect is named with
  // log2 M bits, type 2 ones are known to both), Bob marks which of hers have no partner (message 4).
  // Simulated the same way: the hash comparison is replaced by the true membership.
  double sus_bits3 = 0, sus_bits4 = 0;
  if (P.repair && !suspv.empty()) {
    unordered_map<long, vector<int>> sa, sb;
    for (long i = 0; i < NT; ++i) {
      if (!susp[fpv[i]]) continue;
      if (inA(i)) sa[fpv[i]].push_back((int)i);
      if (inB(i)) sb[fpv[i]].push_back((int)i);
    }
    for (long v : suspv) {
      for (int i : sa[v]) ua[i] = !inB(i);
      for (int i : sb[v]) bstate[i] = inA(i) ? 0 : 5;
      sus_bits3 += (susp[v] == 1 ? log2((double)M) : 0.0) + 8 + 32.0 * (double)sa[v].size();
      sus_bits4 += max(8.0, (double)sa[v].size());
    }
    R.nsusp = (long)suspv.size();
    if (P.verbose >= 2) for (long v : suspv) dbg_bucket(susp[v] == 1 ? "suspect (type 1)" : "suspect (type 2)", v);
  }
  const bool p1_fail = P.repair && hid_fail;   // the first finder located nothing (Alice says so in message 3)

  // ---------------- message 3 : A -> B ----------------
  // Ambiguous buckets, executed for real. For each listed fingerprint v Bob holds candidates bc, Alice
  // holds ac. t = ceil(log2 #candidates) (at least 1). Bob picks the first salt index j for which his
  // candidates' t-bit salted hashes are all different and sends it (charged j + 1 bits, in message 2).
  // Alice replies with the t-bit hash of each of her elements there. A candidate of Bob's whose hash she
  // does not send is unique (bstate 3), the others common (bstate 4). If the number of unique ones is not
  // delta, Bob sees it (amb_fail; fail_stage 3).
  double reply_bits = 0, salt_bits = 0;
  bool amb_fail = false;
  long amb_bad = 0;   // repair: buckets where the count is off; they are left to the second finder
  for (long v : amb) {
    auto &bc = bob_at[v];
    auto &ac = alice_at[v];
    int t = 1;
    while ((1 << t) < (int)bc.size()) ++t;
    const u64 mask = ((u64)1 << t) - 1;
    int j = 0;
    vector<u64> hb(bc.size());
    for (;; ++j) {
      bool distinct = true;
      for (size_t x = 0; x < bc.size(); ++x) hb[x] = mix64(eid[bc[x]] ^ mix64(hsalt + (u64)j)) & mask;
      for (size_t x = 0; x < bc.size() && distinct; ++x)
        for (size_t y = x + 1; y < bc.size(); ++y) if (hb[x] == hb[y]) { distinct = false; break; }
      if (distinct || j > 60) break;
    }
    salt_bits += j + 1;
    if (P.repair && susp[v]) continue;   // a suspect: her 32-bit hashes there (above) settle it instead
    reply_bits += (double)t * (double)ac.size();
    vector<u64> ha;
    for (int i : ac) ha.push_back(mix64(eid[i] ^ mix64(hsalt + (u64)j)) & mask);
    int nun = 0;
    for (size_t x = 0; x < bc.size(); ++x) {
      const bool common = find(ha.begin(), ha.end(), hb[x]) != ha.end();
      bstate[bc[x]] = common ? 4 : 3;
      nun += !common;
    }
    if (nun != delta_at[v]) { if (P.repair) ++amb_bad; else amb_fail = true; }   // Bob sees the count is off
  }
  R.b2 += salt_bits;
  // Cost of message 3: replies, the located fingerprints (each named among her occupied ones, + 8 bits),
  // the 32-bit hashes there, 64-bit hash of her result, 16-bit header.
  const double found_bits = 8 + (double)foundv.size() * log2(max(2.0, naocc));
  R.b3 = reply_bits + found_bits + fnd_bits3 + 64 + 16;
  if (P.repair) R.b3 += sus_bits3;
  // ---------------- message 4 : B -> A ----------------
  // 64-bit hash of his result, 16-bit header, the "no partner" bits at the located fingerprints.
  R.b4 = 64 + 16 + fnd_bits4;
  if (P.repair) R.b4 += sus_bits4;
  R.msgs += 2;

  // ---------------- final check (simulated: both results compared directly) ----------------
  // okA / okB: each party's answer is right (scoring against the truth). same: both keep the same common
  // set, which is what the two 64-bit result hashes test. flagged = the protocol notices a failure;
  // silent = the hashes agree although an answer is wrong.
  bool okA = true, okB = true, same = true;
  auto final_check = [&]() {
    okA = okB = same = true;
    vector<char> keepA(n, 1), keepB(n, 1);
    for (long i = 0; i < NA; ++i) {
      const bool uniq = ua[i];
      if (uniq != (i >= n)) okA = false;
      if (i < n) keepA[i] = !uniq;
      else if (!uniq) same = false;          // Alice keeps an element Bob does not have
    }
    for (long i = 0; i < NT; ++i) {
      if (!inB(i)) continue;
      const bool uniq = (bstate[i] == 1 || bstate[i] == 3 || bstate[i] == 5);
      if (uniq != (i >= n + a)) okB = false;
      if (i < n) keepB[i] = !uniq;
      else if (!uniq) same = false;          // Bob keeps an element Alice does not have
    }
    for (long i = 0; i < n && same; ++i) same = (keepA[i] == keepB[i]);
  };
  final_check();

  // ---------------- repair: second finder (in message 4, answered in messages 5 and 6) ----------------
  // Bob holds Alice's result hash after message 3. If his own differs, something was settled wrongly and
  // nobody saw it: typically one element of Alice's and two of Bob's on one fingerprint, where the short
  // hashes of message 3 matched her unique element with one of his. He then adds to message 4 a second
  // set of syndromes, the same construction as the finder of message 2 but over the final presumed-common
  // elements at ALL fingerprints (the ambiguous buckets included) and with a fresh content hash. Its size
  // t2 is rep_base, plus the buckets whose count he saw was off, plus twice the first finder's size if
  // Alice reported that it located nothing. Alice locates the mismatched fingerprints among the ones she
  // occupies and they are settled from scratch: her 32-bit hashes in message 5, his "no partner" bits in
  // message 6, each with a new result hash.
  if (P.repair && !same) {
    R.repaired = 1;
    R.msgs += 2;
    const int t2 = P.rep_base + (int)amb_bad + (p1_fail ? 2 * ft : 0);
    const u64 gs2 = mix64(hsalt ^ 0x5555);
    auto gm2 = [&](long i) { return mix64(eid[i] ^ gs2) & F.mask(); };
    unordered_map<long, u64> d2;
    for (long i = 0; i < NT; ++i) {
      const bool ia = inA(i) && !ua[i];
      const bool ib = inB(i) && !(bstate[i] == 1 || bstate[i] == 3 || bstate[i] == 5);
      if (ia != ib) d2[fpv[i]] ^= gm2(i);
    }
    long nm2 = 0;
    vector<u64> S((size_t)2 * t2, 0);
    for (auto &kv : d2)
      if (kv.second) {
        ++nm2;
        const u64 X = (u64)kv.first + 1;
        u64 pw = kv.second;
        for (int j = 0; j < 2 * t2; ++j) { S[j] ^= pw; pw = F.mul(pw, X); }
      }
    R.mism2 = nm2;
    R.b4 += 2.0 * t2 * F.m + 16;
    const vector<u64> C = berlekamp_massey(F, S);
    const int L = (int)C.size() - 1;
    vector<long> found2;
    if (L >= 1 && L <= t2)
      for (long g0 = 0; g0 < NA;) {
        const long v = fpv[ordA[g0]];
        while (g0 < NA && fpv[ordA[g0]] == v) ++g0;
        const u64 X = (u64)v + 1;
        u64 r = C[0];
        for (int k = 1; k <= L; ++k) r = F.mul(r, X) ^ C[k];
        if (r == 0) found2.push_back(v);
      }
    if (L < 1 || L > t2 || (int)found2.size() != L) found2.clear();   // not located (Alice sees it): the run stays flagged
    vector<char> is2(M, 0);
    for (long v : found2) is2[v] = 1;
    unordered_map<long, int> na2;   // located fingerprint -> elements Alice holds there
    for (long i = 0; i < NT; ++i) {
      if (!is2[fpv[i]]) continue;
      if (inA(i)) { ua[i] = !inB(i); na2[fpv[i]]++; }
      if (inB(i)) bstate[i] = inA(i) ? 0 : 5;
    }
    R.b5 = 8 + 64 + 16;
    R.b6 = 64 + 16;
    for (long v : found2) {
      R.b5 += log2(max(2.0, naocc)) + 32.0 * na2[v];
      R.b6 += max(8.0, (double)na2[v]);
    }
    if (P.verbose >= 2) fprintf(stderr, "  second finder: mismatches %ld, locator degree %d (t = %d), located %zu, buckets with the count off %ld\n", nm2, L, t2, found2.size(), amb_bad);
    final_check();
  }
  R.ok = okA && okB;
  R.flagged = !same || amb_fail;
  if (R.flagged) R.ok = false;
  R.silent = same && !(okA && okB) && !amb_fail;
  if (!R.ok) R.fail_stage = R.repaired ? 6 : amb_fail ? 3 : hid_fail ? 4 : 5;
  R.secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  return R;
}

// ---------------------------------------------------------------------------------------------------
// 8. Options, trials, output
// parse "k:share,k:share,..." into a mix; the shares are normalised to sum to 1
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
  // default mixes: kd0 is the message-1 mix; kd2 has no effect (see Params)
  P.kd0s ="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008";
  P.kd2s = "2:0.203,3:0.127,5:0.493,6:0.002,12:0.005,20:0.080,30:0.090";
  for (int i = 1; i < argc; ++i) {
    string s = argv[i];
    size_t eq = s.find('=');
    if (eq == string::npos) continue;
    string k = s.substr(0, eq), v = s.substr(eq + 1);
    if (k == "n") P.n = atol(v.c_str());
    else if (k == "a") P.a = atol(v.c_str());
    else if (k == "b") P.b = atol(v.c_str());
    else if (k == "c") P.c = atof(v.c_str());
    else if (k == "eta0") P.eta0 = atof(v.c_str());
    else if (k == "eta2") P.eta2 = atof(v.c_str());
    else if (k == "kd0") P.kd0s = v;
    else if (k == "kd2") P.kd2s = v;
    else if (k == "iters") P.iters = atoi(v.c_str());
    else if (k == "giveup") P.giveup = atoi(v.c_str());
    else if (k == "trials") P.trials = atoi(v.c_str());
    else if (k == "threads") P.threads = atoi(v.c_str());
    else if (k == "verbose") P.verbose = atoi(v.c_str());
    else if (k == "stage") P.stage = atoi(v.c_str());
    else if (k == "topup") P.topup = atof(v.c_str());
    else if (k == "topup_max") P.topup_max = atoi(v.c_str());
    else if (k == "topup_grow") P.topup_grow = atof(v.c_str());
    else if (k == "cold_retry") P.cold_retry = atoi(v.c_str());
    else if (k == "ge") P.ge = atoi(v.c_str());
    else if (k == "ge_maxu") P.ge_maxu = atoi(v.c_str());
    else if (k == "ge_s2") P.ge_s2 = atoi(v.c_str());
    else if (k == "ge_kw") P.ge_kw = atoi(v.c_str());
    else if (k == "ge_sets") P.ge_sets = atoi(v.c_str());
    else if (k == "ge_maxunsat") P.ge_maxunsat = atol(v.c_str());
    else if (k == "eps_min") P.eps_min = atof(v.c_str());
    else if (k == "est") P.est = atof(v.c_str());
    else if (k == "est_a") P.est_a = atof(v.c_str());
    else if (k == "est_b") P.est_b = atof(v.c_str());
    else if (k == "est_sigma") P.est_sigma = atof(v.c_str());
    else if (k == "margin") P.margin = atof(v.c_str());
    else if (k == "reest") P.reest = atoi(v.c_str());
    else if (k == "eta_top") P.eta_top = atof(v.c_str());
    else if (k == "top_slope") P.top_slope = atof(v.c_str());
    else if (k == "top_dead") P.top_dead = atof(v.c_str());
    else if (k == "damp") P.damp = atof(v.c_str());
    else if (k == "omp") P.omp = atoi(v.c_str());
    else if (k == "keys") P.keys = v;
    else if (k == "est_a_abs") P.est_a_abs = atof(v.c_str());
    else if (k == "est_b_abs") P.est_b_abs = atof(v.c_str());
    else if (k == "fin_depth") P.fin_depth = atoi(v.c_str());
    else if (k == "fin_maxu") P.fin_maxu = atoi(v.c_str());
    else if (k == "resid_max") P.resid_max = atoi(v.c_str());
    else if (k == "extend") P.extend = atoi(v.c_str());
    else if (k == "qbits") P.qbits = atoi(v.c_str());
    else if (k == "skip") P.skip = atoi(v.c_str());
    else if (k == "ftail") P.ftail = atof(v.c_str());
    else if (k == "fextra") P.fextra = atoi(v.c_str());
    else if (k == "fin_llr") P.fin_llr = atof(v.c_str());
    else if (k == "repair") P.repair = atoi(v.c_str());
    else if (k == "tie_groups") P.tie_groups = atoi(v.c_str());
    else if (k == "tie_red") P.tie_red = atoi(v.c_str());
    else if (k == "rep_base") P.rep_base = atoi(v.c_str());
    else if (k == "seed") P.seed = strtoull(v.c_str(), 0, 10);
  }
  P.kd0 = parse_kd(P.kd0s);
  P.kd2 = parse_kd(P.kd2s);
  // keys=<file> [run]: "FPDFKEYS", three int64 sizes n, a, b, then the 64-bit ids in index order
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
    vector<u64> chk = g_keys;
    sort(chk.begin(), chk.end());
    if (adjacent_find(chk.begin(), chk.end()) != chk.end()) { fprintf(stderr, "keys: two keys share a 64-bit id in %s\n", P.keys.c_str()); return 1; }
  }
  g_omp = max(1, P.omp);
  // trials run on `threads` threads; each trial has its own seed, so the results do not depend on the
  // thread count. verbose prints one line per trial to stderr.
  vector<Result> res(P.trials);
  atomic<int> next{0};
  vector<thread> th;
  for (int t = 0; t < P.threads; ++t)
    th.emplace_back([&]() {
      for (;;) {
        int i = next++;
        if (i >= P.trials) break;
        res[i] = run_trial(P, P.seed * 1000003ULL + (u64)(i + P.skip) * 7919ULL + 4242);
        if (P.verbose) {
          auto &r = res[i];
          fprintf(stderr, "t%d ok=%d stage=%d msgs=%d l0=%ld l2=%ld it=%d/%d top=%d/%d namb=%ld hid=%ld r1=%ld resid=%ld KB=%.3f %.0fs | m1 bp %ld/%ld fix %ld/%ld ext %ld cold %ld | m2 bp %ld/%ld noise %ld mism %ld cw %ld/%ld\n", i,
                  (int)r.ok, r.fail_stage, r.msgs, r.l0, r.l2, r.it1, r.it2, r.top1, r.top2, r.namb, r.hidden, r.r1, r.resid,
                  r.bits() / 8000, r.secs, r.u1, r.w1, r.u1f, r.w1f, r.ext, r.cold, r.u2, r.w2, r.hidden, r.mism, r.cw1, r.cw2);
          if (P.repair) fprintf(stderr, "t%d repair: suspects %ld, ties %ld, located %ld, second finder %d (mismatches %ld)\n", i, r.nsusp, r.ntie, r.nfound, r.repaired, r.mism2);
        }
      }
    });
  for (auto &t : th) t.join();
  // sums over trials (averaged below); fs[k]: trials with fail_stage k
  int ok = 0, flagged = 0, silent = 0, fs[7] = {0, 0, 0, 0, 0, 0, 0}, top1 = 0, top2 = 0;
  double bits = 0, b1 = 0, b2 = 0, b3 = 0, b4 = 0, bt = 0, bl = 0, msgs = 0, it1 = 0, it2 = 0, secs = 0, namb = 0, hid = 0, r1 = 0, l0 = 0, l2 = 0, mism = 0, nfound = 0, ntie = 0;
  map<int, int> mh;
  int ge1 = 0, ncold = 0;
  for (auto &r : res) {
    ok += r.ok; flagged += r.flagged; silent += r.silent; fs[r.fail_stage]++;
    top1 += r.top1; top2 += r.top2;
    bits += r.bits(); b1 += r.b1; b2 += r.b2; b3 += r.b3; b4 += r.b4; bt += r.btop; bl += r.blist;
    msgs += r.msgs; it1 += r.it1; it2 += r.it2; secs += r.secs; namb += r.namb; hid += r.hidden; r1 += r.r1; l0 += r.l0; l2 += r.l2; mism += r.mism; nfound += r.nfound; ntie += r.ntie;
    mh[r.msgs]++;
    ge1 += (int)r.ge1; ncold += (int)r.cold;
  }
  const double T = P.trials;
  // the limit LB = log2 C(|A|, a) + log2 C(|B|, b) in bits (eq. (6) of the paper)
  const double lb = (lchoose((double)(P.n + P.a), (double)P.a) + lchoose((double)(P.n + P.b), (double)P.b)) / log(2.0);
  string mhs = "{";
  for (auto &kv : mh) { char buf[40]; snprintf(buf, sizeof buf, "%s\"%d\":%d", mhs.size() > 1 ? "," : "", kv.first, kv.second); mhs += buf; }
  mhs += "}";
  // One JSON line. Averages are per trial; KB = 8000 bits. Keys:
  //   ok, flagged, silent       trials exact / failed and detected / failed and not detected
  //   fail_m1 .. fail_final     trials by fail_stage: 1 message 1 not decoded, 2 message 2 unreadable,
  //                             3 ambiguous bucket count off, 4 finder failed, 5 only the final hashes differ
  //   avg_KB, lb_KB, over_lb    cost per trial, the limit, their ratio
  //   avg_msgs, msgs_hist       messages per trial and their histogram; top1 (sum) top-up requests; top2 0
  //   KB_m1 .. KB_m4            messages 1-4 (KB_m2 includes the list and the salts); KB_top all top-ups;
  //   KB_list                   the ambiguous-bucket list alone (already in KB_m2)
  //   l0, l2                    rows of message 1 (base); bits of message 2 parts (a) + (b)
  //   it1, it2                  BP iterations of message 1; it2 always 0
  //   namb                      ambiguous buckets; hidden: always 0 (see mism)
  //   r1                        flipped second Gray bits not among the starting variables
  //   mism, found               fingerprints with mismatched presumed-common content / located by the finder
  //   ntie                      tie buckets in message 2 (b)
  //   ge1, cold                 sums: successful elimination finishes, cold restarts of BP
  printf("{\"kb_bits\":8000,\"n\":%ld,\"a\":%ld,\"b\":%ld,\"c\":%.1f,\"eta0\":%.3f,\"eta2\":%.3f,\"damp\":%.2f,\"est\":%.2f,\"est_a\":%.2f,\"est_b\":%.2f,\"est_sigma\":%.3f,\"margin\":%.3f,\"stage\":%d,\"seed\":%llu,\"trials\":%d,\"ok\":%d,"
         "\"flagged\":%d,\"silent\":%d,\"fail_m1\":%d,\"fail_m2\":%d,\"fail_amb\":%d,\"fail_hid\":%d,\"fail_final\":%d,"
         "\"avg_KB\":%.4f,\"lb_KB\":%.4f,\"over_lb\":%.4f,\"avg_msgs\":%.2f,\"msgs_hist\":%s,\"top1\":%d,\"top2\":%d,"
         "\"KB_m1\":%.4f,\"KB_m2\":%.4f,\"KB_m3\":%.4f,\"KB_m4\":%.4f,\"KB_top\":%.4f,\"KB_list\":%.4f,"
         "\"l0\":%.0f,\"l2\":%.0f,\"it1\":%.0f,\"it2\":%.0f,\"namb\":%.1f,\"hidden\":%.2f,\"r1\":%.2f,\"mism\":%.2f,\"found\":%.2f,\"ntie\":%.1f,\"ge1\":%d,\"cold\":%d,\"secs\":%.1f,"
         "\"kd0\":\"%s\",\"kd2\":\"%s\"",
         P.n, P.a, P.b, P.c, P.eta0, P.eta2, P.damp, P.est, P.est_a, P.est_b, P.est_sigma, P.margin, P.stage, (unsigned long long)P.seed, P.trials, ok, flagged, silent, fs[1], fs[2], fs[3], fs[4], fs[5],
         bits / T / 8000, lb / 8000, bits / T / lb, msgs / T, mhs.c_str(), top1, top2, b1 / T / 8000, b2 / T / 8000, b3 / T / 8000,
         b4 / T / 8000, bt / T / 8000, bl / T / 8000, l0 / T, l2 / T, it1 / T, it2 / T, namb / T, hid / T, r1 / T, mism / T, nfound / T, ntie / T, ge1, ncold, secs / T,
         P.kd0s.c_str(), P.kd2s.c_str());
  // repair = 1 adds: repaired (trials in which the second finder ran), fail_rep (trials it did not save),
  // susp / mism2 (suspects and second-finder mismatches per trial), KB_m5, KB_m6 (the two extra messages;
  // the second finder's syndromes are in KB_m4), and the options
  if (P.repair) {
    double nsusp = 0, mism2 = 0, b5 = 0, b6 = 0;
    int repaired = 0;
    for (auto &r : res) { nsusp += r.nsusp; mism2 += r.mism2; b5 += r.b5; b6 += r.b6; repaired += r.repaired; }
    printf(",\"repair\":1,\"tie_groups\":%d,\"tie_red\":%d,\"rep_base\":%d,\"repaired\":%d,\"fail_rep\":%d,\"susp\":%.2f,\"mism2\":%.2f,\"KB_m5\":%.4f,\"KB_m6\":%.4f",
           P.tie_groups, P.tie_red, P.rep_base, repaired, fs[6], nsusp / T, mism2 / T, b5 / T / 8000, b6 / T / 8000);
  }
  printf("}\n");
  return 0;
}
