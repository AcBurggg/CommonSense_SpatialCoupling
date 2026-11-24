// honest/sim.cpp -- round3/sim.cpp + honest accounting (all opt-in via honest=1; honest=0 reproduces
//   round3 field for field, new JSON keys appended). See honest/NOTES.md:
//   (a) d = |A delta B| is not known: Bob sends |B|, h(B) and a parity-strata estimator (PSE) in a
//       counted pre-message; Alice sizes l = ratio * dhat1 * est_margin; Bob re-estimates d from plane 0
//       (SW priors) and from y mod 8 (decoder priors, announced in r1), and aborts early if l / dhat2 is
//       below abort_ratio;
//   (b) detected failures (and aborts) are retried with a fresh matrix / seeds and a larger sketch, and
//       every attempt's bits and messages are charged; averages cover ALL trials;
//   (c) the verdict ack (1 bit, 1 message) and the set-hash placement (h(B) sent so that the last sender
//       attaches its h(D)) are charged; Alice's first message counts as a message.
//
// round3/sim.cpp = merge of firstmsg, r1sw (r1clip) and later (later_pool), see ROUND3.md.
// firstmsg/sim.cpp -- combined_bt/sim.cpp + first-message levers (all opt-in, see NOTES.md here):
//   sw_bp: Bob refines the SW plane priors with element-level BP over his own set on the view
//          y mod 2^p he already holds (Slepian-Wolf with Bob's set as side information);
//   per-plane LDPC degree profiles (sw_dv2 / sw_f2b / sw_fhb / sw_dmax2) and entropy diagnostics.
// With the new flags off it reproduces combined_bt/sim.cpp field for field (new JSON keys appended).
//
// combined_bt/sim.cpp -- combined/sim.cpp + backtrack's decoder=bt (BP, then a margin-verified local
// flip/swap search on the exact posterior of the party's mod-8 view; see NOTES.md here). With bt off
// (any decoder other than bt, sa_float=0, bp_float=0) it reproduces combined/sim.cpp field for field.
//
// combined/sim.cpp -- costlayer/sim.cpp (best bytes) + jointdec's incremental S_A containment check
// (fp=sa, replaces fp=end), jointdec's decoder options (decoder=jd = BP + exact noise mass + active
// set; commit_first), a mod-q overflow list that keeps Bob's S_A exact under first=sw (sa_ovf), and
// two SW first-message decoder fixes that remove most NACK rounds (sw_list: local GF(2) list
// decoding of unreliable bits checked against a lengthened plane hash; sw_nodup: LDPC construction
// without weight-2 codewords). All additions are opt-in: default flags reproduce bidir_sim.cpp and
// costlayer's flags reproduce costlayer/sim.cpp. See NOTES.md in this directory.
//
// bidir_sim.cpp -- bidirectional CommonSense (neither A nor B contains the other) with uniform or
// spatially coupled (SC) counting sketches.
//
// Build:  clang++ -O3 -std=c++17 -o bidir_sim bidir_sim.cpp -lpthread
// Usage:  ./bidir_sim key=value ...   (see parse_args)
//
// Protocol: a port of the ping-pong loop in bin/two_party.cpp. Alice sends M1_A (cost: the
// mod-q + BCH tuning of doro_parameter_tuning, here for a Skellam difference); both parties then
// share the residual r = M1_B - M1_A - M(x_B + x_A), and alternately decode (Bob first), send the
// residual (cost: rANS with a moment-fitted Skellam, as in two_party.cpp), send fingerprints of
// newly decoded elements (the SMF that prevents common hallucinations), and, once in the
// collision-resolving stage, send (finger1, finger2) pairs for decoded elements that hit the other
// party's fingerprints. Same status machine, resolving round and max rounds as two_party.cpp.
//
// Per-party decoders (decoder=...):
//   mp : port of Doro::DoroDecoder (L2 MP, then L1 once resolving; k = 5 "5-in-3" repair; peel cap
//        2.5 |A delta B| on the shared peel counter), i.e. CommonSense as published.
//   bp : sum-product BP over the party's own candidates. The other party's not-yet-decoded unique
//        elements are modelled as Poisson noise subtracted from each row, with the noise rate
//        moment-fitted per block of rows from the party's view of the residual. Messages persist
//        across rounds (warm start); the decoded set is re-decided every round, so earlier
//        mistakes can be undone. Elements blocked by the other party's fingerprints are clamped to 0
//        during collision avoidance, exactly like the MP decoder.
//
// Success = both decoded sets exactly right. A "silent error" is zero residual with a wrong set.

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
#include <map>
#include <mutex>
#include <queue>
#include <set>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// ----------------------------------------------------------------------------- RNG / hashing
static inline uint64_t splitmix64(uint64_t &x) {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}
static inline uint64_t mix(uint64_t x) { return splitmix64(x); }
struct Rng {
  uint64_t s;
  explicit Rng(uint64_t seed) : s(seed) {}
  uint64_t next() { return splitmix64(s); }
  uint64_t below(uint64_t n) { return (uint64_t)(((__uint128_t)next() * n) >> 64); }
};

// ----------------------------------------------------------------------------- params
struct Params {
  long n_common = 100000, dA = 1000, dB = 1000;
  int k = 5;
  long l = 17000;
  std::string matrix = "uniform";
  long W = 0;
  double wfrac = 0.0;
  std::string offsets = "uni";
  std::string decoder = "mp";
  std::string dec_label;       // the decoder as given on the command line (jd maps to bp + options)
  int trials = 8, threads = 8;
  uint64_t seed = 1;
  int max_rounds = 10;        // "max comm rounds" in threshold3.json
  int resolving_round = 3;    // two_party.cpp default
  double failure_rate = 1e-7; // two_party.cpp default (divided by |B \ A| like the original)
  int bp_iters = 400, bp_min_iters = 10, bp_stable = 3;
  double bp_tol = 0.05;       // stop when max |change in LLR| < tol for bp_stable iterations
  double bp_damp = 0.5;
  double commit_llr = 3.0;    // BP: newly commit only when LLR > this; keep while LLR > 0
  long block_rows = 0;        // BP noise-fit / adaptive-coding block; 0 = auto (W/4 or l/64)
  int verbose = 0;
  // ---- costlayer additions (defaults reproduce bidir_sim.cpp exactly)
  std::string fp = "smf";     // smf: CommonSense SMF fingerprints + resolving stage (paper)
                              // end: no avoidance; one two-stage disjointness check at the end,
                              //      common hallucinations reverted (residual-neutral backtracking)
  int modq = 0;               // >0: the whole protocol works on counters mod q (BP only): first
                              //     message = M1_A mod q (log2 q bits/counter, no BCH), residuals
                              //     coded mod q, BP check nodes are cyclic (sum = w mod q)
  int sethash = 0;            // 1: 64-bit set hash h(A) + h(D_A) to verify the end state (counted)
  int hdr = -1;               // count |D_sender| in every message (17 bits); -1 = auto (on unless fp=smf & modq=0)
  int long_hash = 32;         // second-stage hash length of the end check
  int final_msg = -1;         // count the final "residual is zero" message; -1 = auto (as hdr)
  int trace = 0;              // 1: per-message breakdown in the JSON line
  int resid_q = 0;            // >0 (with modq): residual messages after the first are sent mod resid_q
  int ctx = 0;                // 1: also offer the context-adaptive residual coder (ctx_bits)
  std::string first = "cs";   // cs: CommonSense mod-q + BCH (cost model only)
                              // sw: multilevel Slepian-Wolf: M1_A mod 2 raw + LDPC syndromes of
                              //     bit planes 1 and 2, decoded by Bob (simulated); protocol runs mod 8
  double sw_alpha = 1.10;     // initial syndrome rows = sw_alpha * H_plane * l + sw_beta
  double sw_beta = 0;
  int sw_dv = 3;              // LDPC variable degree
  double sw_inc = 0.02;       // incremental redundancy step (fraction of l) after a NACK
  int sw_iters = 300;
  double sw_f2 = 0, sw_fh = 0, sw_alpha2 = 0, sw_clamp = 30;
  int sw_dmax = 8;
  std::string noise = "moment";  // BP noise rate: moment (per-block fit, original) | count | max | exact
  double noise_floor = 0.0;
  // ---- combined additions (costlayer + jointdec; defaults reproduce bidir_sim.cpp exactly)
  // fp=sa: jointdec's incremental S_A containment check (smf=0 verify=2) instead of SMF / end check
  int sa_ovf = 1;             // fp=sa with modq: Alice appends the (almost always empty) list of rows
                              // where her commit count S_A >= q, so Bob knows S_A exactly (counted);
                              // 0 = naive (Bob treats S_A == 0 mod q as an empty row; diagnostic only)
  int sa_hash = 0;            // bits per suspect hash; 0 = auto
  int sa_strict = 1;          // auto hash size: 1 = failure_rate / dB per batch (SMF's target), 0 = failure_rate
  int sa_cont = 1;            // if the final verification leaves a nonzero residual, keep decoding
  double commit_first = -1;   // commit threshold in each party's first decode (-1 = commit_llr)
  double active_tol = 0;      // >0: active-set BP schedule (skip rows whose variables did not move)
  int sw_only = 0;            // 1: simulate only the SW first message (rate / increment statistics)
  double sw_grow = 1.0;       // SW increment t has size sw_inc * sw_grow^(t-1)
  int sw_list = 0;            // >0: local GF(2) list decoding of unreliable SW bits, <= 2^sw_list hash tests
  double sw_list_thr = 0.5;   //     (plane hash lengthened by sw_list bits); bits with abs(LLR) <= thr are unknowns
  int sw_nodup = 0;           // 1: LDPC construction without weight-2 codewords (no two variables share a check set of size <= 2)
  // ---- combined_bt additions (backtrack's decoder=bt on the combined stack; all opt-in)
  int bt = 0;                 // set by decoder=bt: BP (jd base) + margin-verified local search
  int bt_ls = 1;              // local search (flips + swaps) on the exact posterior after BP
  double bt_margin = 3.0;     // commit only if reversing (with the best compensating swap) costs > margin nats
  double bt_margin_first = -1;// margin in each party's first decode (-1 = bt_margin)
  int bt_mode = 2;            // 2: margin only (backtrack's headline); 1: margin AND BP LLR > commit threshold
  int bt_dfs = 1;             // bounded DFS for rows the current x cannot explain (centred c - w < 0)
  int bt_dfs_nodes = 20000;
  int bp_float = 0;           // 1: blocked-but-not-final candidates float (prior float_prior), never newly committed
  double float_prior = 0.3;
  int bt_warm = 0;            // bt: start the search from the current commitments OR BP's decisions (0: BP only)
  double bt_floor = -1e9;     // bt: a NEW commit also needs BP LLR > bt_floor (default: no floor)
  int sa_float = 0;           // fp=sa: Bob's candidates whose k rows became covered by S_A since his last
                              // decode (possible mirrors of Alice's ghosts) float for that decode
  // ---- firstmsg additions (all opt-in)
  int sw_bp = 0;              // bitmask: 1 = plane-1 priors from Bob's element BP on y mod 2, 2 = plane 2 on y mod 4
  int sw_bp_iters = 30;
  double sw_bp_damp = 0.0;    // damping of the variable-to-check probabilities
  double sw_bp_mix = 1.0;     // prior LLR = mix * element-BP LLR + (1 - mix) * Skellam LLR
  int sw_dv2 = -1, sw_dmax2 = -1;   // plane-2 LDPC profile (-1: same as plane 1)
  double sw_f2b = -1, sw_fhb = -1;
  int sw_q = 8;               // first=sw: Bob learns y mod sw_q (4 or 8); the protocol then runs mod sw_q
  // ---- r1sw additions (Bob's first residual r1 as multilevel LDPC syndromes, decoded by Alice
  // jointly with her own set-BP; all opt-in, r1sw=0 reproduces combined_bt)
  int r1sw = 0;               // 1: code r1 with Alice's side information (joint set + syndrome BP)
  double r1_a[3] = {0.9, 0.9, 0.9};  // initial syndrome rows of plane p = r1_a[p] * Hemp_p * l
  double r1_inc = 0.02;       // NACK increment per failing plane (fraction of l)
  int r1_iters = 300;         // joint BP iterations per attempt
  int r1_dv = 3;              // LDPC variable degree (+ f2 / fh / dmax mix as in the first message)
  double r1_f2 = 0.4, r1_fh = 0.1;
  int r1_dmax = 10;
  int r1_nodup = 1;
  int r1_tries = 30;          // NACKs before falling back to sending the failing planes raw
  int r1_list = 0;            // >0: GF(2) list decoding per plane (plane hash lengthened by r1_list bits)
  double r1_list_thr = 0.5;
  double r1_damp = 0.5;       // damping of Alice's variable-to-row messages in the joint BP
  int r1_inner = 1;           // LDPC check-node sweeps per joint iteration
  int r1_hash = 32;           // plane hash bits
  int r1_warm = 0;            // 1: Alice's first decode starts from the joint BP's messages
  int r1clip = 0;             // 1: Bob sends min(r1, 0) on rows with r1 in {1,2,3} (+16-bit sum); Alice decodes with
                              // ambiguous rows and sends r2 - pos1; the next contexts use what Alice holds
  double r1_dope = 0;         // fraction of rows of r1 sent exactly (ctx coder) before the syndromes
  int r1_only = 0;            // tuning aid: stop the protocol after r1
  int r1_stall = 60;          // stop an attempt early if the number of unsatisfied checks has not
                              // improved for this many iterations
  // ---- later additions (compact later messages / cut rounds; all opt-in, defaults = combined_bt)
  int later_diag = 0;         // 1: print, per residual message, the receiver-side model cross-entropy
  double later_pc = 0.95;     // receiver model: P(a committed own element is a true unique)
  double later_pm = 0.8;      // receiver model: P(the sender mirrors a false commit)
  double later_temp = 1.0, later_shift = 0.0;  // receiver model: logit calibration of q2c
  int later_pq = 0;           // 1: pre-query. With sa_float, Bob also queries (hash, same batch as his
                              // suspects) every candidate he deferred in this decode that stays covered
                              // by S_A even after this batch's suspects are reverted (the predicted
                              // final suspects). Alice's answer certifies it (Bob commits it before his
                              // next decode) or blocks it, so the final decode rarely has new suspects
                              // and the protocol ends without the answer round.
                              // 2: the pre-queries use SHORT hashes (later_pqf) and only a "no"
                              //    (exact: no covered element of A matches) is acted on; 3: as 2 but
                              //    every deferred candidate is pre-queried (no coverage filter)
  double later_pq_llr = 1e9;  // pre-query also floating uncommitted candidates with BP LLR > this
  double later_pqf = 32;      // short pre-query hash: ceil(log2(pool * later_pqf)) bits (false "maybe" ~ 1/pqf)
  int later_pool = 0;         // 1: Alice matches a query only against A_cov = her elements whose k rows
                              //    are all covered by her commitments (a queried element is covered, so
                              //    "no" stays exact); she announces ceil(log2 |A_cov|) (5 bits) in each
                              //    message and the hash is sized for that pool instead of all of A
  int later_2s = 0;           // 1: two-stage suspect queries. Bob sends a SHORT hash (later_pqf sizing) per
                              //    suspect; no pool match = exact "no" (certified); a match = "maybe" +
                              //    Alice sends the extension bits of her matching element(s) (short +
                              //    extension = the full hash length); Bob confirms (1 bit, next message)
                              //    and Alice reverts the confirmed pair at her next turn (pairs are
                              //    residual-neutral, so the delay costs no decoding)
  int later_end = 0;          // 1: if Alice's decode zeroed the residual and added no new commitment
                              //    (and no pre-query was certified), Bob's coverage cannot have grown,
                              //    so his verification message (always empty then) is skipped
  // ---- irregular additions (this directory; all opt-in, kdist empty = regular k, round3 bit for bit)
  std::string kdist;          // per-element degree mix "d1:w1,d2:w2,..." (weights normalised). Each
                              // element's degree is a public function of its key (hash -> CDF), so both
                              // parties compute it for any element; it then takes the first d rows of
                              // the element's usual row stream.
  std::vector<int> kd_deg;    // parsed kdist
  std::vector<double> kd_cdf;
  double kavg = 5;            // public expected degree (= k when regular); sets mu_a, mu_b, mass, noise
  int kmax = 5, kmin = 5;
  uint64_t kd_salt = 0xDE6DE6DE6ULL;  // degree hash salt (public)
  // row-irregular graph ("rowsplit=f:a"): the first round(f*l) rows form a public block that receives
  // edges 0..a-1 of every element, the other rows receive edges a..k-1. Per-row load then differs
  // between the blocks (the per-row entropy is concave in the load, so the first message shrinks);
  // every model (SW priors, Bob's sw_bp noise, exact noise mass) uses the public per-row mass.
  double rs_f = 0;
  int rs_a = 0;
  // ---- honest additions (all opt-in; honest=0 reproduces round3/sim.cpp)
  int honest = 0;             // 1: honest driver (estimate, retries, verdict ack, all messages counted)
  int est = 1;                // honest: 1 = d estimated (PSE pre-message + Bob's refinements); 0 = oracle d
  int est_m = 256;            // PSE bins per level
  int est_levels = 0;         // PSE levels (0 = auto)
  double est_margin = 1.0;    // l = ratio * dhat1 * est_margin
  double abort_ratio = 0;     // Bob aborts after the first message if l / dhat2 < abort_ratio (0 = never)
  double retry_ratio = -1;    // retry sketch: l = max(retry_grow * l_prev, retry_ratio * dhat2) (-1 = ratio)
  double retry_grow = 1.2;
  int max_attempts = 4;
  int dref = 1;               // decoders use Bob's refined dhat2 (y mod 8 MLE, 20 bits in r1); 0 = dhat1
  int sw_p0 = 1;              // Bob's SW priors use the plane-0 parity estimate of d (0 = dhat1)
  double d_err = 0;           // diagnostic (oracle): decoder priors use (1 + d_err) * true dA, dB
  double ratio_arg = -1;      // ratio as given on the command line
  double d1 = -1;             // set by the driver: Alice's estimate dhat1 (sizes l, sets her SW rates)
  uint64_t salt = 0;          // matrix hash salt (0 = round3's matrix); retries use a fresh one
  double sw_dscale = 1.0;     // honest: Alice's SW rate model uses sw_dscale * dhat1
  int est_only = 0;           // diagnostic: only run the PSE (estimator accuracy / cost statistics)
};
static long rs_L1(const Params &P) { return std::lround(P.rs_f * P.l); }

// irregular: the degree of an element (public: a function of its key only)
static inline int elem_degree(const Params &P, uint64_t key) {
  if (P.kd_deg.empty()) return P.k;
  double u = (double)(mix(key ^ P.kd_salt) >> 11) / 9007199254740992.0;
  for (size_t i = 0; i < P.kd_cdf.size(); ++i)
    if (u < P.kd_cdf[i]) return P.kd_deg[i];
  return P.kd_deg.back();
}

// ----------------------------------------------------------------------------- matrix
static long window_of(const Params &P) {
  if (P.matrix == "uniform") return P.l;
  long W = P.W > 0 ? P.W : (long)std::llround(P.wfrac * P.l);
  return std::max<long>(std::min<long>(W, P.l), 4L * P.k);
}

static void element_rows(const Params &P, long W, uint64_t key, int32_t *out, int k) {
  Rng rng((key * 0x9E3779B97F4A7C15ULL ^ 0xD1B54A32D192ED03ULL) ^ P.salt);
  long base = 0, range = P.l;
  bool tle = false;
  if (P.matrix != "uniform") {
    base = (long)rng.below(P.l - W + 1);
    range = W;
    tle = P.offsets == "tle";
  }
  const long L1 = P.rs_a > 0 ? rs_L1(P) : 0;
  for (int t = 0; t < k; ++t) {
    if (P.rs_a > 0) { base = t < P.rs_a ? 0 : L1; range = t < P.rs_a ? L1 : P.l - L1; }
    while (true) {
      int32_t r = (int32_t)(base + ((tle && t == 0) ? 0 : (long)rng.below(range)));
      bool dup = false;
      for (int u = 0; u < t; ++u) dup |= out[u] == r;
      if (!dup) { out[t] = r; break; }
    }
  }
}

// expected edges per element landing in each row (sum over the k edges)
static std::vector<double> row_edge_mass(const Params &P) {
  std::vector<double> mass(P.l, 0.0);
  if (P.matrix == "uniform" && P.rs_a > 0) {
    const long L1 = rs_L1(P);
    for (long j = 0; j < P.l; ++j) mass[j] = j < L1 ? (double)P.rs_a / L1 : (double)(P.k - P.rs_a) / (P.l - L1);
    return mass;
  }
  if (P.matrix == "uniform") {
    for (auto &m : mass) m = P.kavg / P.l;
    return mass;
  }
  if (!P.kd_deg.empty()) { fprintf(stderr, "kdist needs matrix=uniform\n"); exit(1); }
  long W = window_of(P), npos = P.l - W + 1;
  for (long j = 0; j < P.l; ++j) {
    long lo = std::max(0L, j - (npos - 1)), hi = std::min(W - 1, j);
    double frac = lo <= hi ? (double)(hi - lo + 1) / ((double)npos * W) : 0.0;  // one uniform edge
    double m = 0;
    if (P.offsets == "tle") m = (P.k - 1) * frac + ((j < npos) ? 1.0 / npos : 0.0);
    else m = P.k * frac;
    mass[j] = m;
  }
  return mass;
}

// ----------------------------------------------------------------------------- instance
enum : uint8_t { COMMON = 0, A_ONLY = 1, B_ONLY = 2 };
struct Instance {
  long N, l;
  int k;                      // regular degree (P.k); with kdist only legacy code paths read it
  double kavg = 0;            // public expected degree
  std::vector<uint64_t> key;
  std::vector<uint8_t> type;
  std::vector<int32_t> cols;  // CSR: element e owns cols[off[e] .. off[e+1])  (= N*k when regular)
  std::vector<int64_t> off;   // N+1
  std::vector<uint8_t> dg;    // per-element degree (public function of the key)
  std::vector<int32_t> y;     // M1_B - M1_A
};

static void build_cols(const Params &P, Instance &I);
static void build_instance(const Params &P, uint64_t seed, Instance &I) {
  I.N = P.n_common + P.dA + P.dB;
  I.l = P.l;
  I.k = P.k;
  I.kavg = P.kavg;
  Rng rng(seed);
  I.key.resize(I.N);
  for (auto &x : I.key) x = rng.next();
  I.type.assign(I.N, COMMON);
  for (long e = 0; e < P.dA; ++e) I.type[e] = A_ONLY;
  for (long e = P.dA; e < P.dA + P.dB; ++e) I.type[e] = B_ONLY;
  build_cols(P, I);
}
// honest: (re)build the public matrix and y for the current P.l / P.salt, keeping the sets
// (round4: CSR edge storage from irregular; the per-element degree depends only on the key)
static void build_cols(const Params &P, Instance &I) {
  I.l = P.l;
  I.k = P.k;
  I.kavg = P.kavg;
  long W = window_of(P);
  I.dg.resize(I.N);
  I.off.assign(I.N + 1, 0);
  for (long e = 0; e < I.N; ++e) { I.dg[e] = (uint8_t)elem_degree(P, I.key[e]); I.off[e + 1] = I.off[e] + I.dg[e]; }
  I.cols.resize((size_t)I.off[I.N]);
  for (long e = 0; e < I.N; ++e) element_rows(P, W, I.key[e], &I.cols[(size_t)I.off[e]], I.dg[e]);
  I.y.assign(I.l, 0);
  for (long e = 0; e < I.N; ++e) {
    int s = I.type[e] == B_ONLY ? 1 : I.type[e] == A_ONLY ? -1 : 0;
    if (s)
      for (int64_t t = I.off[e]; t < I.off[e + 1]; ++t) I.y[I.cols[(size_t)t]] += s;
  }
}

// ----------------------------------------------------------------------------- Skellam / coding costs
// pmf of Poi(a) - Poi(b) for |z| <= zmax
static std::map<int, double> skellam_pmf(double a, double b, double eps = 1e-18) {
  std::map<int, double> pmf;
  if (a < 1e-12 && b < 1e-12) { pmf[0] = 1.0; return pmf; }
  int zmax = (int)std::ceil(a + b + 12 * std::sqrt(a + b) + 25);
  auto lpois = [](int x, double m) {
    if (m < 1e-300) return x == 0 ? 0.0 : -INFINITY;
    return -m + x * std::log(m) - std::lgamma(x + 1.0);
  };
  for (int z = -zmax; z <= zmax; ++z) {
    double p = 0;
    for (int yv = std::max(0, -z); yv <= zmax; ++yv) {
      double lp = lpois(z + yv, a) + lpois(yv, b);
      if (lp > -800) p += std::exp(lp);
    }
    if (p >= eps) pmf[z] = p;
  }
  return pmf;
}

// rANS cost in bits of `data` under the frequency table `pmf`, mirroring RansWrapper:
// 15-bit cumulative quantization, symbols with zero quantized frequency (or missing) escape with
// (32-bit index + symbol bytes); "default mode" when only one symbol survives.
static double rans_bits(const std::map<int, double> &pmf, const std::vector<int32_t> &data,
                        int symbol_bytes) {
  const double scale = 32768.0;
  double total = 0;
  for (auto &kv : pmf) total += kv.second;
  std::unordered_map<int, uint32_t> freq;
  double cum = 0;
  uint32_t prev = 0;
  int nonzero = 0;
  for (auto &kv : pmf) {
    cum += kv.second;
    uint32_t c = (uint32_t)(cum * scale / total);
    freq[kv.first] = c - prev;
    nonzero += (c - prev) > 0;
    prev = c;
  }
  double bits = 1;  // default-mode marker
  const double escape = 32 + 8.0 * symbol_bytes;
  if (nonzero == 1) {
    bits += 8.0 * symbol_bytes;
    for (int v : data) {
      auto it = freq.find(v);
      if (it == freq.end() || it->second == 0) bits += escape;
    }
    return bits;
  }
  bits += 32;  // flush
  for (int v : data) {
    auto it = freq.find(v);
    if (it == freq.end() || it->second == 0) bits += escape;
    else bits += -std::log2(it->second / scale);
  }
  return bits;
}

static void mean_var(const std::vector<int32_t> &v, size_t lo, size_t hi, double &m, double &s) {
  double n = (double)(hi - lo), sum = 0, sq = 0;
  for (size_t i = lo; i < hi; ++i) { sum += v[i]; sq += (double)v[i] * v[i]; }
  m = sum / n;
  s = n > 1 ? (sq - n * m * m) / (n - 1) : 0;
}

// two_party.cpp: residual message = rANS under moment-fitted Skellam + 64 bits of parameters
// mod-q helpers: a counter known mod q is represented by its centred residue in (-q/2, q/2]
static inline int center_mod(int v, int q) {
  int c = ((v % q) + q) % q;
  return c > q / 2 ? c - q : c;
}
static std::map<int, double> fold_pmf(const std::map<int, double> &pmf, int q) {
  if (q <= 0) return pmf;
  std::map<int, double> f;
  for (auto &kv : pmf) f[center_mod(kv.first, q)] += kv.second;
  return f;
}
static std::vector<int32_t> centered(const std::vector<int32_t> &r, int q) {
  if (q <= 0) return r;
  std::vector<int32_t> c(r.size());
  for (size_t i = 0; i < r.size(); ++i) c[i] = center_mod(r[i], q);
  return c;
}

static double residual_bits_global(const std::vector<int32_t> &r0, int q = 0) {
  std::vector<int32_t> r = centered(r0, q);
  double m, s;
  mean_var(r, 0, r.size(), m, s);
  double mu1 = std::max(0.0, (m + s) / 2), mu2 = std::max(0.0, (s - m) / 2);
  return rans_bits(fold_pmf(skellam_pmf(mu1, mu2), q), r, 2) + 64;
}

// Block-adaptive variant: one Skellam fit per block of rows (1-bit "all zero" flag per block,
// 16 bits of quantized parameters otherwise), one rANS stream.
static double residual_bits_blocks(const std::vector<int32_t> &r0, long block, int q = 0) {
  std::vector<int32_t> r = centered(r0, q);
  double bits = 32;
  for (size_t lo = 0; lo < r.size(); lo += block) {
    size_t hi = std::min(r.size(), lo + (size_t)block);
    bool zero = true;
    for (size_t i = lo; i < hi && zero; ++i) zero = r[i] == 0;
    bits += 1;
    if (zero) continue;
    double m, s;
    mean_var(r, lo, hi, m, s);
    double mu1 = std::max(0.0, (m + s) / 2), mu2 = std::max(0.0, (s - m) / 2);
    std::vector<int32_t> part(r.begin() + lo, r.begin() + hi);
    bits += 16 + rans_bits(fold_pmf(skellam_pmf(mu1, mu2), q), part, 2) - 33;  // 2 x 8-bit log-quantized rates; stream overhead counted once
  }
  return bits;
}

// Context-adaptive residual coder (costlayer). Codes the new residual row by row with an adaptive
// (Krichevsky-Trofimov) frequency model per context, where the context is built only from data
// both sides already hold: the residual the sender received (c1) and, optionally, the one before
// it (c2). No table is transmitted (the decoder updates the same counts); symbols outside
// [-SMAX, SMAX] escape with 32 + 16 bits. Ideal arithmetic-coding cost, + 32 bits of flush.
static double ctx_bits(const std::vector<int32_t> &r, const std::vector<int32_t> *c1,
                       const std::vector<int32_t> *c2, int q) {
  const int SMAX = 6, NS = 2 * SMAX + 2;  // symbols -SMAX..SMAX + escape
  auto cl = [](int v, int a) { return std::max(-a, std::min(a, v)); };
  const int A1 = 2, A2 = 1;
  int nctx = (c1 ? 2 * A1 + 1 : 1) * (c2 ? 2 * A2 + 1 : 1);
  std::vector<double> cnt((size_t)nctx * NS, 0.5), tot(nctx, 0.5 * NS);
  double bits = 32;
  for (size_t j = 0; j < r.size(); ++j) {
    int v = q > 0 ? center_mod(r[j], q) : r[j];
    int ctx = 0;
    if (c1) ctx = cl(q > 0 ? center_mod((*c1)[j], q) : (*c1)[j], A1) + A1;
    if (c2) ctx = ctx * (2 * A2 + 1) + cl(q > 0 ? center_mod((*c2)[j], q) : (*c2)[j], A2) + A2;
    int s = (v < -SMAX || v > SMAX) ? NS - 1 : v + SMAX;
    double *c = &cnt[(size_t)ctx * NS];
    bits += -std::log2(c[s] / tot[ctx]);
    if (s == NS - 1) bits += 48;
    c[s] += 1;
    tot[ctx] += 1;
  }
  return bits;
}

// First message, ported from doro_parameter_tuning (bin/two_party.cpp) for the Skellam
// difference Poi(mu_b) - Poi(mu_a); returns bits per counter.
static double binom_quantile_up(int n, double p, double q) {
  double lp = n * std::log1p(-p), cdf = 0;
  for (int c = 0; c <= n; ++c) {
    if (c > 0) lp += std::log((double)(n - c + 1) / c) + std::log(p) - std::log1p(-p);
    cdf += std::exp(lp);
    if (cdf >= q - 1e-12) return c;
  }
  return n;
}
static double first_message_bits_per_counter(double mu_b, double mu_a) {
  auto pmf = skellam_pmf(mu_b, mu_a);
  int k2 = pmf.begin()->first - 1, k1 = pmf.rbegin()->first + 1;
  auto cdf = [&](int x) {  // P(X < x)
    double s = 0;
    for (auto &kv : pmf) {
      if (kv.first >= x) break;
      s += kv.second;
    }
    return std::min(1.0, s);
  };
  int mean = (int)std::floor(mu_b - mu_a);
  const double dmin = 1e-9, dmax = 0.1, dfinal = 1e-6, bch_block_err = 0.01;
  double best = INFINITY;
  for (int ub = mean + 1; ub <= k1; ++ub) {
    for (int lb = mean; lb > k2; --lb) {
      double diff_err = 1.0 - cdf(ub) + cdf(lb);
      if (diff_err < dmin || diff_err > dmax) continue;
      int interval = ub - lb, cur_lb = lb, cur_ub = ub;
      double cost = std::log2((double)(ub - lb));
      bool ok = true;
      while (diff_err > dfinal) {
        double pin = 0;
        int midpoint = 0;
        for (int mid = cur_lb; mid <= cur_ub; ++mid) {
          double c = cdf(mid + interval) - cdf(mid - interval);
          if (c > pin) { pin = c; midpoint = mid; }
        }
        double rate = INFINITY;
        for (int order = 5; order <= 15; ++order) {
          int len = (1 << order) - 1;
          int cap = std::max(2, (int)std::ceil(binom_quantile_up(len, diff_err, 1.0 - bch_block_err)));
          double chk = (double)order * cap;
          if (len <= chk) continue;
          rate = std::min(rate, chk / (len - chk));
        }
        if (!std::isfinite(rate)) { ok = false; break; }
        cost += rate;
        interval *= 2;
        diff_err = 1.0 - pin;
        cur_lb = midpoint - interval;
        cur_ub = midpoint + interval;
      }
      if (ok && diff_err <= dfinal) best = std::min(best, cost);
    }
  }
  return best;
}

static double H_skellam(double a, double b) {
  double H = 0;
  for (auto &kv : skellam_pmf(a, b, 1e-15)) H -= kv.second * std::log2(kv.second);
  return H;
}

// ----------------------------------------------------------------------------- SMF signature lengths
// Ported from signature_length / loss_func / finger_l_size / convex_argmax (lib/probability.hpp).
static double bin_entropy(double p) {
  if (p <= 0 || p >= 1) return 0;
  return -p * std::log2(p) - (1 - p) * std::log2(1 - p);
}
static int log2_ceil(double x) { return (int)std::ceil(std::log2(x)); }
static int finger_l_size(double alpha, double beta, double eps, double b) {
  if (alpha < 1e-30 || alpha > 1e30) return 0;
  return (int)std::ceil(-std::log2(eps) + std::log2(alpha) + std::log2(beta) + std::log2(b));
}
static double loss_func(double alpha, double beta, double b, double eps) {
  double p1 = 1 - std::exp(-beta);
  double e1 = bin_entropy(p1);
  double p2 = 1 - std::exp(-alpha * beta);
  double e2 = bin_entropy(p2 * p1);
  double recon = beta * (alpha * p1 + p2) * (finger_l_size(alpha, beta, eps, b) + log2_ceil(b / beta));
  return (e1 + e2 + recon) / beta;
}
template <typename F>
static double convex_argmax(F f, double lb, double ub, double epsilon) {
  double mid = (lb + ub) / 2, fmid = f(mid), flb = f(lb), fub = f(ub);
  while (fmid < flb && ub - lb > epsilon) { ub = mid; mid = (lb + ub) / 2; fmid = f(mid); }
  while (fmid < fub && ub - lb > epsilon) { lb = mid; mid = (lb + ub) / 2; fmid = f(mid); }
  while (ub - lb > epsilon) {
    bool right = ub - mid > mid - lb;
    double &farther = right ? ub : lb, &closer = right ? lb : ub;
    double nm = (mid + farther) / 2, fn = f(nm);
    if (fn > fmid) { closer = mid; mid = nm; fmid = fn; }
    else farther = nm;
  }
  return mid;
}
static std::pair<int, int> signature_length(double amb, double bma, double failure_rate) {
  if (bma < 1 || amb < 1) return {1, 0};
  bma *= 1.25;
  double alpha = amb / bma;
  auto lam = [&](double beta) { return -loss_func(alpha, 1.0 / beta, bma, failure_rate); };
  double p = convex_argmax(lam, 2.0, 50.0, 0.01);
  int s = (int)std::ceil(bma * p);
  return {s, finger_l_size(alpha, 1.0 / p, failure_rate, s)};
}

// ----------------------------------------------------------------------------- party (shared parts)
struct Shared {
  std::vector<int32_t> r;  // residual counters (the shared "doro" code)
  long peels = 0;          // DoroCode::num_peels, shared by both decoders
};

struct Party {
  const Instance *I;
  Shared *S;
  int sign;                         // +1 Bob (values 0/1), -1 Alice (values -1/0)
  long d_own;                       // |own unique| (prior)
  std::vector<int32_t> elems;       // local -> global
  std::vector<int64_t> row_start;   // CSR: row -> edge slots (local*k + t)
  std::vector<int64_t> row_edges;
  std::vector<int8_t> val;          // current decoded value per local (0 or sign)
  // SMF state
  uint32_t finger_s = 1;
  int finger_l = 0;
  uint64_t fseed = 0, rseed = 0;
  std::vector<uint8_t> other_fingers;            // fingerprints_ (received)
  std::vector<std::vector<int32_t>> my_fingers;  // my_fingerprints_: finger -> locals
  std::vector<uint8_t> finger_sent;              // fingers already sent
  std::vector<int32_t> new_elements;
  std::vector<uint8_t> is_new;
  std::vector<std::pair<uint32_t, uint64_t>> unresolved;
  std::vector<int32_t> unresolved_ids;  // local ids
  std::vector<uint8_t> blocked_forever;  // reverted common hallucinations
  std::vector<uint8_t> certified;        // fp=sa: a membership query proved the element is mine only
  bool resolving = false;
  long deferred = 0;  // combined_bt: floating candidates this decode would have committed (progress)
  std::vector<uint8_t> deferred_v;  // later: which candidates were deferred in the last decode

  int k() const { return I->k; }   // regular degree (legacy paths: mp, r1sw; both refuse kdist)
  std::vector<int64_t> loff;        // irregular: local -> first edge slot (= local*k when regular)
  std::vector<int32_t> eown;        // irregular: edge slot -> local (= slot / k when regular)
  int deg(long local) const { return I->dg[elems[local]]; }
  int64_t slot(long local, int t) const { return loff[local] + t; }
  int32_t row_of(long local, int t) const { return I->cols[(size_t)I->off[elems[local]] + t]; }
  uint32_t finger(long local) const {
    return (uint32_t)(((__uint128_t)mix(I->key[elems[local]] ^ fseed) * finger_s) >> 64);
  }
  uint64_t resolve_hash(long local) const {
    uint64_t h = mix(I->key[elems[local]] ^ rseed);
    return finger_l >= 64 ? h : (h & ((1ULL << finger_l) - 1));
  }
  bool blocked(long local) const {
    return blocked_forever[local] || certified[local] ||
           (!resolving && finger_s > 1 && other_fingers[finger(local)]);
  }

  void init(const Instance &inst, Shared &sh, int sgn, long d, uint32_t fs, int fl, uint64_t fsd,
            uint64_t rsd) {
    I = &inst; S = &sh; sign = sgn; d_own = d;
    finger_s = fs; finger_l = fl; fseed = fsd; rseed = rsd;
    elems.clear();
    for (long e = 0; e < inst.N; ++e) {
      bool mine = sgn > 0 ? inst.type[e] != A_ONLY : inst.type[e] != B_ONLY;
      if (mine) elems.push_back((int32_t)e);
    }
    const long n = (long)elems.size();
    loff.assign(n + 1, 0);
    for (long v = 0; v < n; ++v) loff[v + 1] = loff[v] + deg(v);
    eown.resize((size_t)loff[n]);
    for (long v = 0; v < n; ++v)
      for (int t = 0; t < deg(v); ++t) eown[(size_t)slot(v, t)] = (int32_t)v;
    row_start.assign(inst.l + 1, 0);
    for (long v = 0; v < n; ++v)
      for (int t = 0; t < deg(v); ++t) row_start[row_of(v, t) + 1]++;
    for (long j = 0; j < inst.l; ++j) row_start[j + 1] += row_start[j];
    row_edges.resize(row_start.back());
    std::vector<int64_t> fill(row_start.begin(), row_start.end() - 1);
    for (long v = 0; v < n; ++v)
      for (int t = 0; t < deg(v); ++t) row_edges[fill[row_of(v, t)]++] = slot(v, t);
    val.assign(n, 0);
    other_fingers.assign(finger_s, 0);
    my_fingers.assign(finger_s, {});
    finger_sent.assign(finger_s, 0);
    is_new.assign(n, 0);
    blocked_forever.assign(n, 0);
    certified.assign(n, 0);
    new_elements.clear();
    unresolved.clear();
    unresolved_ids.clear();
    resolving = false;
  }

  // DoroCode::peel(element, delta) on the shared code + result bookkeeping
  void peel(long local, int delta) {
    S->peels++;
    for (int t = 0; t < deg(local); ++t) S->r[row_of(local, t)] -= delta;
    val[local] = (int8_t)(val[local] + delta);
  }
  void mark_new(long local) {
    if (!is_new[local]) { is_new[local] = 1; new_elements.push_back((int32_t)local); }
  }
  void clear_new() {
    for (int32_t v : new_elements) is_new[v] = 0;
    new_elements.clear();
  }
  bool has_new_elements() const { return !new_elements.empty(); }

  // update_fingerprints(): returns the delta bit vector
  std::vector<int32_t> update_fingerprints() {
    std::vector<int32_t> delta(finger_s, 0);
    for (long v = 0; v < (long)val.size(); ++v) {
      if (!val[v]) continue;
      uint32_t f = finger(v);
      if (!finger_sent[f]) { delta[f] = 1; finger_sent[f] = 1; }
      auto &lst = my_fingers[f];
      if (std::find(lst.begin(), lst.end(), (int32_t)v) == lst.end()) lst.push_back((int32_t)v);
    }
    return delta;
  }
  void load_fingerprints(const std::vector<int32_t> &delta) {
    for (uint32_t f = 0; f < finger_s; ++f)
      if (delta[f]) other_fingers[f] = 1;
  }
  void add_unresolved_elements() {
    for (int32_t v : new_elements)
      if (val[v] && finger_s > 1 && other_fingers[finger(v)]) {
        unresolved.push_back({finger(v), resolve_hash(v)});
        unresolved_ids.push_back(v);
      }
  }
  // this = other_decoder in two_party.cpp; `dec` holds the unresolved elements
  int resolve_collision(Party &dec) {
    int collisions = 0;
    for (size_t i = 0; i < dec.unresolved.size(); ++i) {
      auto [f1, f2] = dec.unresolved[i];
      for (int32_t mine : my_fingers[f1]) {
        if (resolve_hash(mine) != f2) continue;
        ++collisions;
        int32_t theirs = dec.unresolved_ids[i];
        if (val[mine]) { int c = val[mine]; peel(mine, -c); }
        if (dec.val[theirs]) { int c = dec.val[theirs]; dec.peel(theirs, -c); }
        blocked_forever[mine] = 1;
        dec.blocked_forever[theirs] = 1;
        on_revert(mine);
        dec.on_revert(theirs);
        break;
      }
    }
    dec.unresolved.clear();
    dec.unresolved_ids.clear();
    return collisions;
  }
  virtual void on_revert(long) {}
  virtual void enter_resolving() { resolving = true; }
  virtual long decode() = 0;
  virtual ~Party() {}
};

// ----------------------------------------------------------------------------- MP (DoroDecoder port)
struct MPParty : Party {
  double lb, ub;
  bool l2 = true;
  long max_peels = 0;
  std::vector<int32_t> str;
  struct Entry {
    int32_t prio;
    uint64_t key;
    int32_t idx;
    bool operator<(const Entry &o) const { return prio != o.prio ? prio < o.prio : key < o.key; }
  };
  std::priority_queue<Entry> pq;
  std::vector<int32_t> acc, touched;
  std::vector<uint8_t> is_touched;
  std::set<std::pair<int32_t, int32_t>> pairs_5in3;

  void setup(long max_peels_) {
    lb = sign > 0 ? 0 : -1;
    ub = sign > 0 ? 1 : 0;
    max_peels = max_peels_;
    str.assign(elems.size(), 0);
    acc.assign(elems.size(), 0);
    is_touched.assign(elems.size(), 0);
  }
  int32_t sense(long v) const {
    int32_t s = 0;
    for (int t = 0; t < k(); ++t) s += S->r[row_of(v, t)];
    return s;
  }
  int32_t get_median(long v) const {
    int32_t sig[64];
    for (int t = 0; t < k(); ++t) sig[t] = S->r[row_of(v, t)];
    int32_t median = 0;
    int32_t *mid = sig + k() / 2;
    std::nth_element(sig, mid, sig + k());
    if (k() % 2 == 0) {
      int32_t *mid2 = mid - 1;
      std::nth_element(sig, mid2, mid);
      if ((long)(*mid) * (*mid2) < 0) median = 0;
      else if (std::abs(*mid) > std::abs(*mid2)) median = *mid2;
    } else median = *mid;
    return median;
  }
  int32_t sense_l1(long v) const {
    int32_t med = get_median(v);
    double o = 0, nw = 0;
    for (int t = 0; t < k(); ++t) {
      int32_t x = S->r[row_of(v, t)];
      o += std::abs(x);
      nw += std::abs(x - med);
    }
    return (int32_t)(o - nw);
  }
  int32_t strength_to_delta(long v, int32_t strength) const {
    double normalized = l2 ? (double)strength / k() : (double)get_median(v);
    double cur = val[v], nv = std::max(lb, std::min(ub, cur + normalized)), delta = nv - cur;
    if (std::fabs(delta) < 0.50001) return 0;
    return (int32_t)std::lround(delta);
  }
  void add_pq(long v, int32_t strength, int32_t delta) {
    str[v] = strength;
    bool fp_ok = finger_s <= 1 || !other_fingers[finger(v)];
    if ((resolving || fp_ok) && delta != 0)
      pq.push({std::abs(strength), I->key[elems[v]], (int32_t)v});
  }
  bool pq_empty() {
    while (!pq.empty()) {
      if (pq.top().prio == std::abs(str[pq.top().idx])) return false;
      pq.pop();
    }
    return true;
  }
  void scan() {
    for (long v = 0; v < (long)elems.size(); ++v) {
      int32_t s = l2 ? sense(v) : sense_l1(v);
      add_pq(v, s, strength_to_delta(v, s));
    }
  }
  void notify(int32_t row, int32_t change) {
    for (int64_t p = row_start[row]; p < row_start[row + 1]; ++p) {
      int32_t nb = (int32_t)(row_edges[p] / k());
      if (!is_touched[nb]) { is_touched[nb] = 1; touched.push_back(nb); acc[nb] = 0; }
      acc[nb] += change;
    }
  }
  void update_neighbors(long element, bool append_53) {
    for (int32_t nb : touched) {
      if (append_53 && k() == 5 && nb != element && std::abs(acc[nb]) >= 3)
        pairs_5in3.insert({std::min<int32_t>(element, nb), std::max<int32_t>(element, nb)});
      int32_t ns = l2 ? str[nb] + acc[nb] : sense_l1(nb);
      add_pq(nb, ns, strength_to_delta(nb, ns));
      is_touched[nb] = 0;
    }
    touched.clear();
  }
  bool peel_until_empty(long hard_cap) {
    while (!pq_empty()) {
      Entry t = pq.top();
      int32_t delta = strength_to_delta(t.idx, str[t.idx]);
      if (delta == 0) { pq.pop(); continue; }
      mark_new(t.idx);
      peel(t.idx, delta);
      for (int u = 0; u < k(); ++u) notify(row_of(t.idx, u), -delta);
      update_neighbors(t.idx, true);
      if (S->peels > hard_cap) return false;
    }
    return true;
  }
  void resolve_5in3() {
    for (auto [e1, e2] : pairs_5in3) {
      int v1 = val[e1], v2 = val[e2];
      if (!v1 && !v2) continue;
      int vv = v1 ? v1 : v2;
      int32_t cur = v1 ? e1 : e2, oth = v1 ? e2 : e1;
      int32_t strength = (sense(cur) - sense(oth)) * (-vv);
      if (strength >= 3) {
        peel(cur, -vv);
        peel(oth, vv);
        mark_new(oth);
      }
    }
  }
  long decode() override {
    long before = S->peels;
    while (!pq.empty()) pq.pop();
    clear_new();
    scan();
    long hard_cap = before + 60L * (long)elems.size() / 10 + 100000;
    for (int rnd = 0; rnd < 100; ++rnd) {
      if (!peel_until_empty(hard_cap)) break;
      if (resolving && l2) { l2 = false; scan(); }
      if (max_peels > 0 && S->peels >= max_peels) break;
      if (pq_empty()) break;
    }
    if (resolving && !pairs_5in3.empty()) resolve_5in3();
    unresolved.clear();
    unresolved_ids.clear();
    if (resolving) add_unresolved_elements();
    while (!pq.empty()) pq.pop();
    return S->peels - before;
  }
};

// ----------------------------------------------------------------------------- BP party
struct BPParty : Party {
  const Params *P = nullptr;
  const Party *other = nullptr;  // only its decoded COUNT is read (= the message header)
  double K_ = 5;
  std::vector<float> q2c, c2v;
  std::vector<double> tot;
  std::vector<double> noise;  // per row Poisson noise rate (other party's undecoded uniques)
  long block = 1024;
  bool started = false;
  long iters_total = 0;
  std::vector<double> mass;  // public expected edges per element per row (noise=exact)
  int n_decodes = 0;

  void setup(const Params &prm, long block_rows) {
    P = &prm;
    block = block_rows;
    mass = row_edge_mass(prm);
    size_t ne = (size_t)loff.back();
    double pi = std::min(0.5, std::max(1e-9, (double)d_own / elems.size()));
    q2c.assign(ne, (float)pi);
    c2v.assign(ne, 0.f);
    tot.assign(elems.size(), 0.0);
    noise.assign(I->l, 0.0);
  }

  // w_j = sign * (r_j + sum of my own committed contributions) = own positives - other's noise
  void view(std::vector<int32_t> &w) const {
    w = S->r;
    for (long v = 0; v < (long)val.size(); ++v)
      if (val[v])
        for (int t = 0; t < deg(v); ++t) w[row_of(v, t)] += val[v];
    if (sign < 0)
      for (auto &x : w) x = -x;
  }

  // ---- state of one decode, kept for the bt search (combined_bt refactor; same arithmetic)
  std::vector<int32_t> w;          // the party's view (centred residues mod q when modq > 0)
  std::vector<uint8_t> frozen;     // 1: clamped to 0, 2: clamped to 1
  std::vector<uint8_t> floating;   // takes part in BP / search with float_prior, never newly committed
  std::vector<uint8_t> float_mask; // set by the protocol before a decode (sa_float), cleared after
  std::vector<uint8_t> amb;        // r1clip: per row, bitmask of possible view residues (0 = exact); cleared after a decode
  double prior_llr = 0, float_llr = 0;
  long floated_total = 0;
  bool any_float = false;
  double var_prior(long v) const { return floating[v] ? float_llr : prior_llr; }

  long decode() override {
    bp_core();
    const long n = (long)elems.size();
    const double cthr = (n_decodes == 0 && P->commit_first >= 0) ? P->commit_first : P->commit_llr;
    std::vector<uint8_t> want(n, 0);
    for (long v = 0; v < n; ++v)
      // hysteresis: a new commitment needs confidence, an existing one only a positive LLR
      want[v] = frozen[v] ? frozen[v] == 2
                : floating[v] ? val[v] != 0
                : (val[v] ? tot[v] > 0 : tot[v] > cthr);
    deferred = 0;
    deferred_v.assign(n, 0);
    for (long v = 0; v < n; ++v) {
      deferred_v[v] = floating[v] && !val[v] && tot[v] > cthr;
      deferred += deferred_v[v];
    }
    return apply_commit(want);
  }

  // commit the new decision set (want01[v] = 1: element in my difference)
  long apply_commit(const std::vector<uint8_t> &want01) {
    clear_new();
    long changes = 0;
    ++n_decodes;
    for (long v = 0; v < (long)elems.size(); ++v) {
      int want = want01[v] ? sign : 0;
      if (want != val[v]) {
        if (want) mark_new(v);
        peel(v, want - val[v]);
        ++changes;
      }
    }
    unresolved.clear();
    unresolved_ids.clear();
    if (resolving) add_unresolved_elements();
    float_mask.clear();
    amb.clear();
    return changes;
  }

  void bp_core() {
    view(w);
    const int Q = P->modq;
    // mod q: the party only knows w mod q (centred residue); the moment fit uses the residues
    if (Q > 0) w = centered(w, Q);
    if (P->noise == "exact") {
      // jointdec: the other party's not-yet-decoded mass is known from public counts,
      // sum_j w_j = k d_own - k (d_other - c_other), so T = k d_own - sum w (mod q: the centred
      // residues the party actually holds), spread by the public row profile
      double sw = 0;
      for (int32_t x : w) sw += x;
      double T = std::max(0.0, I->kavg * d_own - sw);
      for (size_t j = 0; j < w.size(); ++j)
        noise[j] = std::max(std::max(1e-4, P->noise_floor), mass[j] * T / I->kavg);
    } else
    // per-block Skellam moment fit: E[w] = muS - muN, Var[w] = muS + muN
    for (size_t lo = 0; lo < w.size(); lo += block) {
      size_t hi = std::min(w.size(), lo + (size_t)block);
      double m, s;
      mean_var(w, lo, hi, m, s);
      double muN = std::max(1e-4, (s - m) / 2);
      if (P->noise == "count" && other) {
        // other party's undecoded uniques, from d_other (known to both, as everywhere in this
        // simulator) and its decoded count (sent in every message header); uniform matrix only
        long dec_other = 0;
        for (auto v : other->val) dec_other += v != 0;
        long d_other = other->d_own;
        muN = std::max(1e-4, K_ * std::max(0L, d_other - dec_other) / I->l + P->noise_floor);
      } else if (P->noise == "max" && other) {
        long dec_other = 0;
        for (auto v : other->val) dec_other += v != 0;
        muN = std::max(muN, K_ * std::max(0L, other->d_own - dec_other) / I->l + P->noise_floor);
      }
      for (size_t j = lo; j < hi; ++j) noise[j] = muN;
    }
    const long n = (long)elems.size();
    
    double pi = std::min(0.5, std::max(1e-9, (double)d_own / n));
    const double prior = std::log(pi / (1 - pi)), CL = 30.0;
    prior_llr = prior;
    float_llr = std::log(P->float_prior / (1 - P->float_prior));
    // blocked elements (other party's fingerprints during avoidance, reverted collisions) keep
    // their current state, as in DoroDecoder where they are never pushed to the queue
    // (combined_bt, bp_float=1: blocked elements that are not final -- i.e. not reverted pairs and
    // not certified -- float instead; sa_float: the protocol's float_mask also floats)
    frozen.assign(n, 0);
    floating.assign(n, 0);
    any_float = false;
    for (long v = 0; v < n; ++v) {
      bool fl = (P->bp_float && blocked(v) && !blocked_forever[v] && !certified[v]) ||
                (!float_mask.empty() && float_mask[v] && !blocked(v) && !val[v]);
      if (fl) { floating[v] = 1; any_float = true; ++floated_total; continue; }
      frozen[v] = blocked(v) ? (val[v] ? 2 : 1) : 0;
    }
    for (long v = 0; v < n; ++v)
      if (frozen[v])
        for (int t = 0; t < deg(v); ++t) q2c[slot(v, t)] = frozen[v] == 2 ? 1.f : 0.f;
    std::vector<double> pre, suf, pois;
    std::vector<uint8_t> hard(n, 0);
    const bool active = P->active_tol > 0;   // jointdec active-set schedule (same fixed point)
    std::vector<uint8_t> vchg(active ? n : 0, 1);
    int stable = 0, it = 0;
    for (; it < P->bp_iters; ++it) {
      for (long j = 0; j < I->l; ++j) {
        int64_t s0 = row_start[j], s1 = row_start[j + 1];
        long deg = (long)(s1 - s0);
        if (deg == 0) continue;
        if (active && it > 0) {
          bool any = false;
          for (int64_t p = s0; p < s1 && !any; ++p) any = vchg[eown[row_edges[p]]];
          if (!any) continue;
        }
        int wj = w[j];
        double mu = noise[j];
        if (Q > 0) {
          // cyclic check: (sum of own edges - Poisson noise) = w_j (mod Q)
          int wm = ((wj % Q) + Q) % Q;
          int nq = (int)std::ceil(mu + 8 * std::sqrt(mu) + 6);
          pois.assign(Q, 0.0);
          for (int x = 0; x <= nq; ++x)
            pois[((-x) % Q + Q) % Q] +=
                std::exp(-mu + (x ? x * std::log(std::max(mu, 1e-300)) : 0.0) - std::lgamma(x + 1.0));
          pre.assign((size_t)(deg + 1) * Q, 0.0);
          suf.assign((size_t)(deg + 1) * Q, 0.0);
          for (int i = 0; i < Q; ++i) pre[i] = pois[i];
          suf[(size_t)deg * Q] = 1.0;
          for (long t = 0; t < deg; ++t) {
            double q = q2c[row_edges[s0 + t]];
            const double *c = &pre[t * Q];
            double *nx = &pre[(t + 1) * Q], mx = 0;
            for (int i = 0; i < Q; ++i) { nx[i] = c[i] * (1 - q) + c[(i + Q - 1) % Q] * q; mx = std::max(mx, nx[i]); }
            if (mx > 0) for (int i = 0; i < Q; ++i) nx[i] /= mx;
          }
          for (long t = deg - 1; t >= 0; --t) {
            double q = q2c[row_edges[s0 + t]];
            const double *c = &suf[(t + 1) * Q];
            double *nx = &suf[t * Q], mx = 0;
            for (int i = 0; i < Q; ++i) { nx[i] = c[i] * (1 - q) + c[(i + Q - 1) % Q] * q; mx = std::max(mx, nx[i]); }
            if (mx > 0) for (int i = 0; i < Q; ++i) nx[i] /= mx;
          }
          for (long t = 0; t < deg; ++t) {
            const double *A = &pre[t * Q], *B = &suf[(t + 1) * Q];
            double m0 = 0, m1 = 0;
            if (!amb.empty() && amb[j]) {
              // r1clip: the party only knows that its view residue lies in the set amb[j]
              for (int a = 0; a < Q; ++a) {
                if (!((amb[j] >> a) & 1)) continue;
                for (int i = 0; i < Q; ++i) {
                  m0 += A[i] * B[((a - i) % Q + Q) % Q];
                  m1 += A[i] * B[((a - 1 - i) % Q + Q) % Q];
                }
              }
            } else
            for (int i = 0; i < Q; ++i) {
              m0 += A[i] * B[((wm - i) % Q + Q) % Q];
              m1 += A[i] * B[((wm - 1 - i) % Q + Q) % Q];
            }
            double L;
            if (m1 <= 0 && m0 <= 0) L = 0;
            else if (m1 <= 0) L = -CL;
            else if (m0 <= 0) L = CL;
            else L = std::max(-CL, std::min(CL, std::log(m1) - std::log(m0)));
            c2v[row_edges[s0 + t]] = (float)L;
          }
          continue;
        }
        int nmax = (int)std::ceil(mu + 6 * std::sqrt(mu) + 4);
        nmax = std::max(nmax, -wj + 4);
        if (wj > deg) wj = (int)deg;  // cannot happen without errors; keep the DP bounded
        // pre over v in [-nmax, wj]  (index v + nmax), suf over u in [0, wj + nmax]
        int R = wj + nmax + 1;
        if (R <= 0) { for (int64_t p = s0; p < s1; ++p) c2v[row_edges[p]] = 0.f; continue; }
        pois.assign(nmax + 1, 0.0);
        for (int x = 0; x <= nmax; ++x)
          pois[x] = std::exp(-mu + (x ? x * std::log(std::max(mu, 1e-300)) : 0.0) - std::lgamma(x + 1.0));
        pre.assign((size_t)(deg + 1) * R, 0.0);
        suf.assign((size_t)(deg + 1) * R, 0.0);
        for (int x = 0; x <= nmax; ++x) {
          int v = -x;  // value -x at index v + nmax
          if (v <= wj) pre[v + nmax] = pois[x];
        }
        for (long t = 0; t < deg; ++t) {
          double q = q2c[row_edges[s0 + t]];
          const double *c = &pre[t * R];
          double *nx = &pre[(t + 1) * R];
          double mx = 0;
          for (int i = 0; i < R; ++i) {
            nx[i] = c[i] * (1 - q) + (i ? c[i - 1] * q : 0.0);
            mx = std::max(mx, nx[i]);
          }
          if (mx > 0) for (int i = 0; i < R; ++i) nx[i] /= mx;
        }
        suf[deg * R] = 1.0;
        for (long t = deg - 1; t >= 0; --t) {
          double q = q2c[row_edges[s0 + t]];
          const double *c = &suf[(t + 1) * R];
          double *nx = &suf[t * R];
          double mx = 0;
          for (int i = 0; i < R; ++i) {
            nx[i] = c[i] * (1 - q) + (i ? c[i - 1] * q : 0.0);
            mx = std::max(mx, nx[i]);
          }
          if (mx > 0) for (int i = 0; i < R; ++i) nx[i] /= mx;
        }
        for (long t = 0; t < deg; ++t) {
          const double *A = &pre[t * R], *B = &suf[(t + 1) * R];
          // P(T_-t = target) = sum_v A[v] B[target - v], v in [-nmax, target], target - v < R
          auto at = [&](int target) {
            double s = 0;
            for (int v = -nmax; v <= target; ++v) {
              int u = target - v;
              if (u >= R) continue;
              s += A[v + nmax] * B[u];
            }
            return s;
          };
          double m0 = at(wj), m1 = at(wj - 1);
          double L;
          if (m1 <= 0 && m0 <= 0) L = 0;
          else if (m1 <= 0) L = -CL;
          else if (m0 <= 0) L = CL;
          else L = std::max(-CL, std::min(CL, std::log(m1) - std::log(m0)));
          c2v[row_edges[s0 + t]] = (float)L;
        }
      }
      double max_change = 0;
      for (long v = 0; v < n; ++v) {
        double s = (any_float && floating[v]) ? float_llr : prior;
        for (int t = 0; t < deg(v); ++t) s += c2v[slot(v, t)];
        max_change = std::max(max_change, std::fabs(std::max(-CL, std::min(CL, s)) - std::max(-CL, std::min(CL, tot[v]))));
        tot[v] = s;
        hard[v] = frozen[v] ? frozen[v] == 2 : s > 0;
        if (frozen[v]) { if (active) vchg[v] = it == 0; continue; }
        float mxc = 0;
        for (int t = 0; t < deg(v); ++t) {
          double p = 1.0 / (1.0 + std::exp(-(s - c2v[slot(v, t)])));
          float &q = q2c[slot(v, t)];
          float nq = (float)(P->bp_damp * q + (1 - P->bp_damp) * p);
          mxc = std::max(mxc, std::fabs(nq - q));
          q = nq;
        }
        if (active) vchg[v] = mxc > P->active_tol;
      }
      // converged messages, not merely stable hard decisions: with coupling, confidence grows as
      // a wave over many iterations while the hard decisions can stay flat
      if (it > 0 && max_change < P->bp_tol) ++stable; else stable = 0;
      if (it + 1 >= P->bp_min_iters && stable >= P->bp_stable) { ++it; break; }
    }
    iters_total += it;
  }
};

// ----------------------------------------------------------------------------- BT party (combined_bt)
// backtrack's decoder=bt on the combined stack. BP (jd base: exact noise mass, active set, cyclic
// mod-q check nodes) gives tot[]; then a local search flips / swaps variables on the exact posterior
// of the party's actual view and commits what it verifies.
//   log P(x | view) = sum_j g_j(c_j(x)) + sum_v x_v prior_v,  c_j(x) = #{x_v = 1 in row j}
// With modq = q > 0 (first=sw: q = 8) the party holds only the centred residue w_j of its view mod q,
// so the exact likelihood of row j is the aliased Poisson
//   g_j(c) = log sum_{t >= 0} Poi(((c - w_j) mod q) + q t ; mu_j),
// the same likelihood the cyclic BP check node uses. (q = 0: backtrack's exact rule, c < w impossible.)
struct BTParty : BPParty {
  std::vector<int32_t> c;
  std::vector<uint8_t> x;
  std::vector<double> lgam, lmu, gtab;  // gtab[j*q + r] = g_j for residue r (q > 0)
  long ls_moves = 0, dfs_fixed = 0, dfs_fail = 0, filtered = 0, added = 0, removed = 0;
  static constexpr double BIG = 25.0;
  int Qb = 0;

  double objective() const {
    double s = 0;
    for (long j = 0; j < I->l; ++j) s += g(j, c[j]);
    for (long v = 0; v < (long)x.size(); ++v)
      if (x[v] && !frozen[v]) s += var_prior(v);
    return s;
  }
  std::vector<double> gamb;  // r1clip: gamb[j*q + (cnt mod q)] for rows with an ambiguous view (amb[j] != 0)
  double g(long j, int cnt) const {
    if (Qb > 0) {
      if (!amb.empty() && amb[j]) return gamb[(size_t)j * Qb + ((cnt % Qb) + Qb) % Qb];
      int r = ((cnt - w[j]) % Qb + Qb) % Qb;
      return gtab[(size_t)j * Qb + r];
    }
    int nn = cnt - w[j];
    if (nn < 0) return BIG * nn;
    return nn * lmu[j] - noise[j] - (nn < (int)lgam.size() ? lgam[nn] : std::lgamma(nn + 1.0));
  }
  // signed deficit of row j: how many more 1s the view needs (> 0: unexplainable as is)
  int deficit(long j) const {
    if (Qb > 0 && !amb.empty() && amb[j]) {  // r1clip: the smallest deficit over the possible view residues
      int best = 1 << 20;
      for (int a = 0; a < Qb; ++a)
        if ((amb[j] >> a) & 1) best = std::min(best, std::max(0, -center_mod(c[j] - a, Qb)));
      return best;
    }
    if (Qb > 0) return -center_mod(c[j] - w[j], Qb) > 0 ? -center_mod(c[j] - w[j], Qb) : 0;
    return w[j] - c[j] > 0 ? w[j] - c[j] : 0;
  }
  template <typename F> void for_nbrs(long v, F f) const {
    for (int t = 0; t < deg(v); ++t) {
      int32_t j = row_of(v, t);
      for (int64_t p = row_start[j]; p < row_start[j + 1]; ++p) {
        long u = (long)eown[row_edges[p]];
        if (u != v) f(u);
      }
    }
  }
  double dflip(long v) const {
    int d = x[v] ? -1 : 1;
    double s = d * var_prior(v);
    for (int t = 0; t < deg(v); ++t) {
      int32_t j = row_of(v, t);
      s += g(j, c[j] + d) - g(j, c[j]);
    }
    return s;
  }
  bool has_row(long v, int32_t j) const {
    for (int t = 0; t < deg(v); ++t) if (row_of(v, t) == j) return true;
    return false;
  }
  double dswap(long out, long in) const {  // out: 1 -> 0, in: 0 -> 1
    double s = var_prior(in) - var_prior(out);
    for (int t = 0; t < deg(out); ++t) {
      int32_t j = row_of(out, t);
      if (!has_row(in, j)) s += g(j, c[j] - 1) - g(j, c[j]);
    }
    for (int t = 0; t < deg(in); ++t) {
      int32_t j = row_of(in, t);
      if (!has_row(out, j)) s += g(j, c[j] + 1) - g(j, c[j]);
    }
    return s;
  }
  void flip(long v) {
    int d = x[v] ? -1 : 1;
    x[v] = !x[v];
    for (int t = 0; t < deg(v); ++t) c[row_of(v, t)] += d;
    ++ls_moves;
  }
  void local_search() {
    const long n = (long)elems.size();
    for (int sweep = 0; sweep < 40; ++sweep) {
      bool imp = false;
      for (long v = 0; v < n; ++v)
        if (!frozen[v] && dflip(v) > 1e-9) { flip(v); imp = true; }
      for (long v = 0; v < n; ++v) {
        if (frozen[v] || !x[v]) continue;
        double best = 1e-9;
        long bu = -1;
        for_nbrs(v, [&](long u) {
          if (frozen[u] || x[u]) return;
          double d = dswap(v, u);
          if (d > best) { best = d; bu = u; }
        });
        if (bu >= 0) { flip(v); flip(bu); imp = true; }
      }
      if (!imp) break;
    }
  }
  // gain of reversing v's decision with the best single compensating swap (<= 0 at a local optimum)
  double reverse_gain(long v) const {
    double best = dflip(v);
    for_nbrs(v, [&](long u) {
      if (frozen[u] || x[u] == x[v]) return;
      best = std::max(best, x[v] ? dswap(v, u) : dswap(u, v));
    });
    return best;
  }
  void dfs_repair() {
    std::vector<int32_t> bad;
    for (long j = 0; j < I->l; ++j)
      if (deficit(j) > 0) bad.push_back((int32_t)j);
    for (int32_t j0 : bad) {
      int need = deficit(j0);
      if (need <= 0) continue;
      std::vector<long> cand;
      for (int64_t p = row_start[j0]; p < row_start[j0 + 1]; ++p) {
        long u = (long)eown[row_edges[p]];
        if (!frozen[u] && !x[u]) cand.push_back(u);
      }
      if ((int)cand.size() < need) { ++dfs_fail; continue; }
      std::vector<double> gain(cand.size());
      for (size_t i = 0; i < cand.size(); ++i) gain[i] = dflip(cand[i]);
      std::vector<size_t> ord(cand.size());
      for (size_t i = 0; i < ord.size(); ++i) ord[i] = i;
      std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return gain[a] > gain[b]; });
      double best = -INFINITY;
      std::vector<long> best_set, cur;
      long nodes = 0;
      std::function<void(size_t, double)> rec = [&](size_t pos, double acc) {
        if (++nodes > P_bt_nodes) return;
        if ((int)cur.size() == need) {
          if (acc > best) { best = acc; best_set = cur; }
          return;
        }
        for (size_t i = pos; i < ord.size(); ++i) {
          long u = cand[ord[i]];
          double d = dflip(u);
          flip(u);
          cur.push_back(u);
          rec(i + 1, acc + d);
          cur.pop_back();
          flip(u);
          ls_moves -= 2;
          if (nodes > P_bt_nodes) return;
        }
      };
      rec(0, 0.0);
      if (best_set.empty()) { ++dfs_fail; continue; }  // as in backtrack: best repair is applied
      for (long u : best_set) flip(u);
      ++dfs_fixed;
    }
  }
  long P_bt_nodes = 20000;

  long decode() override {
    bp_core();
    const long n = (long)elems.size();
    Qb = P->modq;
    P_bt_nodes = P->bt_dfs_nodes;
    if ((long)lgam.size() < 256) {
      lgam.resize(256);
      for (int i = 0; i < 256; ++i) lgam[i] = std::lgamma(i + 1.0);
    }
    lmu.resize(I->l);
    for (long j = 0; j < I->l; ++j) lmu[j] = std::log(std::max(noise[j], 1e-4));
    if (Qb > 0) {
      gtab.assign((size_t)I->l * Qb, 0.0);
      double last_mu = -1;
      std::vector<double> row(Qb);
      for (long j = 0; j < I->l; ++j) {
        double mu = std::max(noise[j], 1e-4);
        if (mu != last_mu) {
          int nmax = (int)std::ceil(mu + 10 * std::sqrt(mu) + 3 * Qb + 10);
          for (int r = 0; r < Qb; ++r) {
            double mx = -INFINITY;
            std::vector<double> terms;
            for (int m = r; m <= nmax; m += Qb) {
              double lp = -mu + m * std::log(mu) - (m < 256 ? lgam[m] : std::lgamma(m + 1.0));
              terms.push_back(lp);
              mx = std::max(mx, lp);
            }
            double s = 0;
            for (double lp : terms) s += std::exp(lp - mx);
            row[r] = mx + std::log(s);
          }
          last_mu = mu;
        }
        for (int r = 0; r < Qb; ++r) gtab[(size_t)j * Qb + r] = row[r];
      }
      if (!amb.empty()) {
        // r1clip: g_j(c) = log sum_{a in amb[j]} sum_t Poi(((c - a) mod q) + q t ; mu_j)
        gamb.assign((size_t)I->l * Qb, 0.0);
        for (long j = 0; j < I->l; ++j) {
          if (!amb[j]) continue;
          for (int cm = 0; cm < Qb; ++cm) {
            double mx = -INFINITY, s = 0;
            for (int a = 0; a < Qb; ++a)
              if ((amb[j] >> a) & 1) mx = std::max(mx, gtab[(size_t)j * Qb + ((cm - a) % Qb + Qb) % Qb]);
            for (int a = 0; a < Qb; ++a)
              if ((amb[j] >> a) & 1) s += std::exp(gtab[(size_t)j * Qb + ((cm - a) % Qb + Qb) % Qb] - mx);
            gamb[(size_t)j * Qb + cm] = mx + std::log(s);
          }
        }
      }
    }
    x.assign(n, 0);
    for (long v = 0; v < n; ++v)
      x[v] = frozen[v] ? frozen[v] == 2 : (tot[v] > 0 || (P->bt_warm && val[v] != 0 && !floating[v]));
    c.assign(I->l, 0);
    for (long v = 0; v < n; ++v)
      if (x[v])
        for (int t = 0; t < deg(v); ++t) c[row_of(v, t)]++;
    if (P->bt_ls) {
      local_search();
      if (P->bt_dfs) { dfs_repair(); local_search(); }
    }
    const bool first = n_decodes == 0;
    const double cthr = (first && P->commit_first >= 0) ? P->commit_first : P->commit_llr;
    const double margin = (first && P->bt_margin_first >= 0) ? P->bt_margin_first : P->bt_margin;
    std::vector<uint8_t> want(n, 0);
    deferred = 0;
    deferred_v.assign(n, 0);
    for (long v = 0; v < n; ++v) {
      if (frozen[v]) { want[v] = frozen[v] == 2; continue; }
      if (floating[v]) { want[v] = val[v] != 0; deferred_v[v] = x[v] && !val[v]; deferred += deferred_v[v]; continue; }
      bool bp_ok = val[v] ? tot[v] > 0 : tot[v] > cthr;
      if (!x[v]) { want[v] = 0; filtered += bp_ok && !val[v]; continue; }
      double m = -reverse_gain(v);
      bool ls_ok = val[v] ? m > 0 : (m > margin && tot[v] > P->bt_floor);
      want[v] = P->bt_mode == 2 ? ls_ok : (bp_ok && ls_ok);
      filtered += bp_ok && !ls_ok && !val[v];
    }
    for (long v = 0; v < n; ++v) {
      if (frozen[v] || floating[v]) continue;
      bool bp_ok = val[v] ? tot[v] > 0 : tot[v] > cthr;
      added += want[v] && !bp_ok;
      removed += !want[v] && bp_ok;
    }
    if (P->verbose > 3) {
      // diagnostics only: truth is used for printing, never for a decision
      long tp = 0, fp = 0, tpb = 0, fpb = 0, miss = 0, nown = 0;
      uint8_t mine = sign > 0 ? B_ONLY : A_ONLY;
      for (long v = 0; v < n; ++v) {
        bool truth = I->type[elems[v]] == mine;
        nown += truth;
        bool bp_ok = !frozen[v] && !floating[v] && (val[v] ? tot[v] > 0 : tot[v] > cthr);
        if (want[v]) (truth ? tp : fp)++;
        if (bp_ok) (truth ? tpb : fpb)++;
        if (!want[v] && truth) miss++;
      }
      fprintf(stderr, "    %s decode %d: bt TP %ld FP %ld missed %ld (BP rule: TP %ld FP %ld) of %ld; floating %ld\n",
              sign > 0 ? "Bob" : "Alice", n_decodes, tp, fp, miss, tpb, fpb, nown,
              (long)std::count(floating.begin(), floating.end(), 1));
    }
    return apply_commit(want);
  }
};

// ----------------------------------------------------------------------------- protocol
// ----------------------------------------------------------------------------- SW first message
// Multilevel Slepian-Wolf coding of M1_A with Bob's side information M1_B (costlayer, first=sw).
// Plane 0 (M1_A mod 2) is sent raw. For plane p = 1, 2 (bit p of M1_A), Alice sends the syndrome
// H_p * beta_p of a binary LDPC code (variable degree dv, near-regular check degrees, matrix from a
// public seed) plus a 32-bit hash of the plane. Bob knows M1_A mod 2^p from the lower planes, hence
// y mod 2^p, and computes a prior LLR for each bit from the Skellam model of y = M1_B - M1_A; he
// decodes the syndrome with sum-product BP and checks the hash. On failure he sends a NACK (1 bit)
// and Alice appends sw_inc * l more syndrome rows (fresh random checks of degree ~3l/m); BP
// restarts on the union. Everything sent is counted, every NACK/increment pair adds 2 messages.
// Afterwards Bob knows y mod 8; the rest of the protocol runs mod 8 (exact up to |y| >= 4).
// ----------------------------------------------------------------------------- honest: estimating d
// MLE of d = dA + dB from counters known mod q (uniform matrix): y_j ~ Skellam(k dB / l, k dA / l) mod q
// with dB - dA = delta known from the exchanged set sizes. q = 2 uses only the parity plane.
static double mle_d_mod(const std::vector<int32_t> &y, int q, double k, long l, double delta, double dlo,
                        double dhi) {
  std::vector<double> h(q, 0.0);
  for (int32_t v : y) h[((v % q) + q) % q] += 1;
  auto ll = [&](double d) {
    double mub = std::max(1e-9, k * (d + delta) / 2 / l), mua = std::max(1e-9, k * (d - delta) / 2 / l);
    auto pmf = skellam_pmf(mub, mua, 1e-15);
    std::vector<double> f(q, 0.0);
    for (auto &kv : pmf) f[((kv.first % q) + q) % q] += kv.second;
    double s = 0;
    for (int c = 0; c < q; ++c) s += h[c] * std::log(std::max(f[c], 1e-300));
    return s;
  };
  dlo = std::max(dlo, 0.5);
  dhi = std::max(dhi, dlo * 1.01);
  double a = std::log(dlo), b = std::log(dhi), best = a, bv = -INFINITY;
  const int G = 120;
  for (int i = 0; i <= G; ++i) {
    double x = a + (b - a) * i / G, v = ll(std::exp(x));
    if (v > bv) { bv = v; best = x; }
  }
  double st = (b - a) / G, lo = std::max(a, best - st), hi = std::min(b, best + st);
  for (int it = 0; it < 60; ++it) {  // golden section around the grid optimum
    double m1 = hi - 0.618034 * (hi - lo), m2 = lo + 0.618034 * (hi - lo);
    if (ll(std::exp(m1)) < ll(std::exp(m2))) lo = m1; else hi = m2;
  }
  return std::exp(0.5 * (lo + hi));
}

// Parity-strata estimator (PSE). Public hashes put every element in a level i (trailing zeros of h,
// P(i) = 2^-(i+1), the last level takes the rest) and one of m bins. Bob sends the parity of |B| in
// every (level, bin), entropy coded with the public per-level model p_i = (1 - e^{-2 |B| P(i) / m}) / 2
// (15-bit quantized, one rANS flush). Alice XORs her own parities: bin (i, b) is odd with probability
// (1 - e^{-2 d P(i) / m}) / 2, and she takes the MLE of d over all levels.
struct PSE { double bits = 0, dhat = 0; int levels = 0; };
static PSE pse_estimate(const Params &P, const Instance &I, uint64_t seed) {
  PSE E;
  const long m = std::max(8, P.est_m);
  long nA = 0, nB = 0;
  for (long e = 0; e < I.N; ++e) { nA += I.type[e] != B_ONLY; nB += I.type[e] != A_ONLY; }
  int L = P.est_levels > 0 ? P.est_levels
                           : (int)std::ceil(std::log2((double)std::max(nA, nB) / m)) + 10;
  L = std::max(4, std::min(L, 48));
  E.levels = L;
  std::vector<uint8_t> pa((size_t)L * m, 0), pb((size_t)L * m, 0);
  for (long e = 0; e < I.N; ++e) {
    uint64_t h = mix(I.key[e] ^ seed);
    int lev = std::min(L - 1, (int)__builtin_ctzll(h | (1ULL << 63)));
    uint64_t b = (uint64_t)(((__uint128_t)mix(h ^ 0x5157A7A5ULL) * (uint64_t)m) >> 64);
    size_t c = (size_t)lev * m + b;
    if (I.type[e] != A_ONLY) pb[c] ^= 1;
    if (I.type[e] != B_ONLY) pa[c] ^= 1;
  }
  auto Plev = [&](int i) { return i < L - 1 ? std::ldexp(1.0, -(i + 1)) : std::ldexp(1.0, -(L - 1)); };
  double bits = 32 + 1;  // rANS flush + marker
  std::vector<long> odd(L, 0);
  for (int i = 0; i < L; ++i) {
    double p = (1 - std::exp(-2.0 * nB * Plev(i) / m)) / 2;
    long f1 = std::max(1L, std::min(32767L, std::lround(p * 32768)));
    for (long b = 0; b < m; ++b) {
      size_t c = (size_t)i * m + b;
      bits += -std::log2((pb[c] ? f1 : 32768 - f1) / 32768.0);
      odd[i] += pa[c] ^ pb[c];
    }
  }
  E.bits = bits;
  const double delta = (double)(P.dB - P.dA);  // = |B| - |A|, from the exchanged sizes
  auto ll = [&](double d) {
    double s = 0;
    for (int i = 0; i < L; ++i) {
      double p = (1 - std::exp(-2.0 * d * Plev(i) / m)) / 2;
      p = std::max(1e-12, std::min(0.5 - 1e-12, p));
      s += odd[i] * std::log(p) + (m - odd[i]) * std::log(1 - p);
    }
    return s;
  };
  double a = std::log(std::max(1.0, std::fabs(delta))), b = std::log((double)(nA + nB)), best = a, bv = -INFINITY;
  const int G = 400;
  for (int i = 0; i <= G; ++i) {
    double x = a + (b - a) * i / G, v = ll(std::exp(x));
    if (v > bv) { bv = v; best = x; }
  }
  double st = (b - a) / G, lo = std::max(a, best - st), hi = std::min(b, best + st);
  for (int it = 0; it < 60; ++it) {
    double m1 = hi - 0.618034 * (hi - lo), m2 = lo + 0.618034 * (hi - lo);
    if (ll(std::exp(m1)) < ll(std::exp(m2))) lo = m1; else hi = m2;
  }
  E.dhat = std::exp(0.5 * (lo + hi));
  return E;
}

struct SWStats {
  double bits = 0;
  int extra_msgs = 0, increments = 0;
  int inc_plane[3] = {0, 0, 0};
  double plane_bits[3] = {0, 0, 0};  // incl. hashes / NACKs / increments of that plane
  long list_tests = 0, list_rescues = 0;
  bool ok = true;
  double Hmodel[3] = {0, 0, 0}, Hx[3] = {0, 0, 0}, Hself[3] = {0, 0, 0};  // firstmsg diagnostics (bits/counter)
  long m0[3] = {0, 0, 0};
  double d_p0 = -1;  // honest: Bob's plane-0 parity estimate of d (-1: not used)
};
static double plane_entropy(const std::map<int, double> &pmf, int p) {
  // E[H(bit p of y | y mod 2^p)] under pmf (the M1_B offset only relabels the bit)
  const int m = 1 << p, M = 2 * m;
  std::vector<double> cls(M, 0.0);
  for (auto &kv : pmf) cls[((kv.first % M) + M) % M] += kv.second;
  double H = 0;
  for (int r = 0; r < m; ++r) {
    double a = cls[r], b = cls[r + m], t = a + b;
    if (t > 0) H += t * bin_entropy(a / t);
  }
  return H;
}
static thread_local bool g_sw_diag_sat = false;
static thread_local long g_sw_diag_nerr = 0;
static thread_local double g_sw_diag_maxprior = 0;
// Local list decoding after BP (combined, sw_list=D > 0). Plane-1 bits of rows with odd y carry
// exactly zero prior information in the symmetric case (y and -y give opposite bits), so they act
// like erasures, and two of them sharing all their checks (degree-2 variables) form a stopping set
// BP cannot resolve although the syndrome leaves only 2 candidates. Bob fixes every bit with
// |LLR| > thr, solves the remaining GF(2) system over the unreliable bits U by Gaussian elimination
// and tests each of the <= 2^D solutions against the plane hash (which is lengthened by D bits, so
// the false-accept probability stays <= 2^-32). No extra message, no extra round.
static thread_local int g_sw_list_reason = 0;
static thread_local long g_sw_list_u = 0, g_sw_list_d = 0;
static bool sw_list_decode(long n, const std::vector<std::vector<int32_t>> &rows,
                           const std::vector<uint8_t> &syn, const std::vector<double> &tot,
                           std::vector<uint8_t> &hard, const std::vector<uint8_t> &truth, int D,
                           double thr, long &tests) {
  std::vector<int32_t> U, pos(n, -1);
  for (long j = 0; j < n; ++j)
    if (std::fabs(tot[j]) <= thr) { pos[j] = (int32_t)U.size(); U.push_back((int32_t)j); }
  const long u = (long)U.size();
  g_sw_list_u = u; g_sw_list_d = -1; g_sw_list_reason = 0;
  if (u == 0 || u > 512) { g_sw_list_reason = 1; return false; }
  const int W = (int)((u + 64) / 64);  // u bits + 1 rhs bit
  std::vector<std::vector<uint64_t>> eq;
  for (size_t i = 0; i < rows.size(); ++i) {
    std::vector<uint64_t> e(W, 0);
    uint8_t rhs = syn[i];
    bool any = false;
    for (int32_t v : rows[i]) {
      if (pos[v] >= 0) { e[pos[v] / 64] ^= 1ULL << (pos[v] % 64); any = true; }
      else rhs ^= hard[v];
    }
    if (!any) { if (rhs) { g_sw_list_reason = 2; return false; } continue; }  // a fixed bit is wrong
    if (rhs) e[u / 64] ^= 1ULL << (u % 64);
    eq.push_back(e);
  }
  // Gaussian elimination (reduced row echelon form)
  std::vector<int32_t> pivcol;
  size_t r = 0;
  for (long c = 0; c < u && r < eq.size(); ++c) {
    size_t p = r;
    while (p < eq.size() && !((eq[p][c / 64] >> (c % 64)) & 1)) ++p;
    if (p == eq.size()) continue;
    std::swap(eq[p], eq[r]);
    for (size_t q = 0; q < eq.size(); ++q)
      if (q != r && ((eq[q][c / 64] >> (c % 64)) & 1))
        for (int w = 0; w < W; ++w) eq[q][w] ^= eq[r][w];
    pivcol.push_back((int32_t)c);
    ++r;
  }
  for (size_t q = r; q < eq.size(); ++q)
    if ((eq[q][u / 64] >> (u % 64)) & 1) { g_sw_list_reason = 3; return false; }  // inconsistent
  std::vector<uint8_t> isp(u, 0);
  for (int32_t c : pivcol) isp[c] = 1;
  std::vector<int32_t> fr;
  for (long c = 0; c < u; ++c) if (!isp[c]) fr.push_back((int32_t)c);
  g_sw_list_d = (long)fr.size();
  if ((long)fr.size() > D) { g_sw_list_reason = 4; return false; }
  std::vector<uint8_t> x(u);
  for (uint64_t mask = 0; mask < (1ULL << fr.size()); ++mask) {
    std::fill(x.begin(), x.end(), 0);
    for (size_t f = 0; f < fr.size(); ++f) x[fr[f]] = (mask >> f) & 1;
    for (size_t q = 0; q < r; ++q) {
      uint8_t b = (eq[q][u / 64] >> (u % 64)) & 1;
      for (int32_t c : fr) if ((eq[q][c / 64] >> (c % 64)) & 1) b ^= x[c];
      x[pivcol[q]] = b;
    }
    ++tests;
    bool match = true;  // plane hash test (simulated as equality with the truth)
    for (long j = 0; j < n && match; ++j) match = (pos[j] >= 0 ? x[pos[j]] : hard[j]) == truth[j];
    if (match) { for (long c = 0; c < u; ++c) hard[U[c]] = x[c]; return true; }
  }
  g_sw_list_reason = 5;  // consistent, but the truth is not in the list (a fixed bit is wrong)
  return false;
}
static thread_local long g_sw_list_tests = 0, g_sw_list_rescues = 0;
static int g_sw_verbose = 0;
static bool ldpc_sw_decode(long n, const std::vector<std::vector<int32_t>> &rows,
                           const std::vector<uint8_t> &syn, const std::vector<double> &prior,
                           const std::vector<uint8_t> &truth, int iters, int list_d = 0,
                           double list_thr = 0.5) {
  // edges stored per check; variable sums accumulated per iteration
  const long m = (long)rows.size();
  std::vector<int64_t> off(m + 1, 0);
  for (long i = 0; i < m; ++i) off[i + 1] = off[i] + (long)rows[i].size();
  std::vector<double> c2v(off[m], 0.0), tot(n);
  std::vector<double> tv;
  std::vector<uint8_t> hard(n);
  for (int it = 0; it < iters; ++it) {
    for (long j = 0; j < n; ++j) tot[j] = prior[j];
    for (long i = 0; i < m; ++i)
      for (int64_t e = off[i]; e < off[i + 1]; ++e) tot[rows[i][e - off[i]]] += c2v[e];
    for (long j = 0; j < n; ++j) hard[j] = tot[j] < 0;
    bool sat = true;
    for (long i = 0; i < m && sat; ++i) {
      uint8_t x = syn[i];
      for (int32_t v : rows[i]) x ^= hard[v];
      sat = x == 0;
    }
    if (sat) break;
    for (long i = 0; i < m; ++i) {
      const long d = (long)rows[i].size();
      tv.assign(d, 0.0);
      double prod = 1.0;
      int zeros = 0;
      for (long t = 0; t < d; ++t) {
        double v2c = tot[rows[i][t]] - c2v[off[i] + t];
        v2c = std::max(-30.0, std::min(30.0, v2c));
        tv[t] = std::tanh(v2c / 2);
        if (std::fabs(tv[t]) < 1e-12) ++zeros; else prod *= tv[t];
      }
      for (long t = 0; t < d; ++t) {
        double ex;
        if (zeros == 0) ex = prod / tv[t];
        else if (zeros == 1 && std::fabs(tv[t]) < 1e-12) ex = prod;
        else ex = 0;
        ex = std::max(-0.999999999, std::min(0.999999999, ex));
        double msg = 2 * std::atanh(ex);
        c2v[off[i] + t] = syn[i] ? -msg : msg;
      }
    }
  }
  if (list_d > 0 && hard != truth) {
    if (sw_list_decode(n, rows, syn, tot, hard, truth, list_d, list_thr, g_sw_list_tests)) ++g_sw_list_rescues;
  }
  {
    // diagnostics (verbose>1): did BP satisfy the syndrome, and how many bits are wrong
    long nerr = 0; double maxpw = 0; bool sat = true;
    for (long j = 0; j < n; ++j)
      if (hard[j] != truth[j]) { ++nerr; maxpw = std::max(maxpw, std::fabs(prior[j])); }
    for (long i = 0; i < m && sat; ++i) { uint8_t x = syn[i]; for (int32_t v : rows[i]) x ^= hard[v]; sat = x == 0; }
    g_sw_diag_sat = sat; g_sw_diag_nerr = nerr; g_sw_diag_maxprior = maxpw;
    if (nerr && nerr <= 4 && sat && g_sw_verbose) {
      for (long j = 0; j < n; ++j)
        if (hard[j] != truth[j]) {
          long dg = 0;
          for (long i = 0; i < m; ++i) for (int32_t v : rows[i]) dg += v == j;
          fprintf(stderr, "    wrong bit %ld: degree %ld prior %.2f tot %.2f\n", j, dg, prior[j], tot[j]);
        }
    }
    if (nerr) return false;  // 32-bit plane hash mismatch (false accept 2^-32)
  }
  return true;
}
// ---- firstmsg: Bob-side element BP for the SW plane priors (sw_bp).
// Bob holds his own set B (rows public), and after planes < p he knows w_j = y_j mod Q, Q = 2^p,
// where y_j = S_j - Z_j, S_j = #(B\A elements in row j) (unknown subset of his set, prior dB/|B|
// per element), Z_j = #(A\B elements in row j) ~ Poisson(k dA / l). Sum-product BP with cyclic
// mod-Q checks over his ~|B| candidates gives, per row, the posterior of y_j mod 2Q (row marginal
// with all incoming extrinsic messages) and hence of bit p of M1_A = M1_B - y. Uses only Bob's set,
// the public matrix and counts, and the planes he received.
struct BobGraph {
  long nv = 0; long l = 0;
  std::vector<int32_t> cols;   // CSR over voff (nv*K when regular)
  std::vector<int64_t> voff;   // nv+1
  std::vector<int64_t> rs;     // l+1
  std::vector<int32_t> re;     // edge ids (voff[v]+t), grouped by row
};
static void build_bob_graph(const Instance &I, BobGraph &G) {
  G.l = I.l; G.nv = 0;
  for (long e = 0; e < I.N; ++e) if (I.type[e] != A_ONLY) ++G.nv;
  G.voff.assign(G.nv + 1, 0);
  { long u = 0; for (long e = 0; e < I.N; ++e) if (I.type[e] != A_ONLY) { G.voff[u + 1] = G.voff[u] + I.dg[e]; ++u; } }
  G.cols.resize((size_t)G.voff[G.nv]);
  long v = 0;
  for (long e = 0; e < I.N; ++e)
    if (I.type[e] != A_ONLY) { for (int t = 0; t < I.dg[e]; ++t) G.cols[(size_t)G.voff[v] + t] = I.cols[(size_t)I.off[e] + t]; ++v; }
  G.rs.assign(G.l + 1, 0);
  for (size_t i = 0; i < G.cols.size(); ++i) G.rs[G.cols[i] + 1]++;
  for (long j = 0; j < G.l; ++j) G.rs[j + 1] += G.rs[j];
  G.re.resize(G.cols.size());
  std::vector<int64_t> fill(G.rs.begin(), G.rs.end() - 1);
  for (size_t i = 0; i < G.cols.size(); ++i) G.re[fill[G.cols[i]]++] = (int32_t)i;
}
// returns per-row LLR log P(bit p = 0) / P(bit p = 1) of M1_A; wQ[j] = y_j mod Q in [0, Q)
static void bob_elem_bp(const Params &P, const BobGraph &G, const std::vector<int32_t> &M1B,
                        const std::vector<int> &wQ, int p, const std::vector<double> &mu_a_cls,
                        const std::vector<int> &rcls, double pi, std::vector<double> &llr) {
  const int Q = 1 << p, Q2 = 2 * Q;
  const long l = G.l;
  const double prior = std::log(pi / (1 - pi)), CL = 30.0;
  std::vector<float> q2c(G.cols.size(), (float)pi), c2v(G.cols.size(), 0.f);
  auto noise_mod = [&](int q, double mu_a) {
    std::vector<double> pm(q, 0.0);
    int nq = (int)std::ceil(mu_a + 8 * std::sqrt(mu_a) + 6);
    for (int x = 0; x <= nq; ++x)
      pm[((-x) % q + q) % q] += std::exp(-mu_a + (x ? x * std::log(std::max(mu_a, 1e-300)) : 0.0) - std::lgamma(x + 1.0));
    return pm;
  };
  // per public row class (one class unless rowsplit)
  std::vector<std::vector<double>> pqc, pq2c;
  for (double m : mu_a_cls) { pqc.push_back(noise_mod(Q, m)); pq2c.push_back(noise_mod(Q2, m)); }
  std::vector<double> pre, suf;
  for (int it = 0; it < P.sw_bp_iters; ++it) {
    for (long j = 0; j < l; ++j) {
      int64_t s0 = G.rs[j], s1 = G.rs[j + 1];
      long deg = (long)(s1 - s0);
      if (deg == 0) continue;
      int wm = wQ[j];
      pre.assign((size_t)(deg + 1) * Q, 0.0);
      suf.assign((size_t)(deg + 1) * Q, 0.0);
      for (int i = 0; i < Q; ++i) pre[i] = pqc[rcls[j]][i];
      suf[(size_t)deg * Q] = 1.0;
      for (long t = 0; t < deg; ++t) {
        double q = q2c[G.re[s0 + t]];
        const double *c = &pre[t * Q];
        double *nx = &pre[(t + 1) * Q], mx = 0;
        for (int i = 0; i < Q; ++i) { nx[i] = c[i] * (1 - q) + c[(i + Q - 1) % Q] * q; mx = std::max(mx, nx[i]); }
        if (mx > 0) for (int i = 0; i < Q; ++i) nx[i] /= mx;
      }
      for (long t = deg - 1; t >= 0; --t) {
        double q = q2c[G.re[s0 + t]];
        const double *c = &suf[(t + 1) * Q];
        double *nx = &suf[t * Q], mx = 0;
        for (int i = 0; i < Q; ++i) { nx[i] = c[i] * (1 - q) + c[(i + Q - 1) % Q] * q; mx = std::max(mx, nx[i]); }
        if (mx > 0) for (int i = 0; i < Q; ++i) nx[i] /= mx;
      }
      for (long t = 0; t < deg; ++t) {
        const double *A = &pre[t * Q], *B = &suf[(t + 1) * Q];
        double m0 = 0, m1 = 0;
        for (int i = 0; i < Q; ++i) {
          m0 += A[i] * B[((wm - i) % Q + Q) % Q];
          m1 += A[i] * B[((wm - 1 - i) % Q + Q) % Q];
        }
        double L;
        if (m1 <= 0 && m0 <= 0) L = 0;
        else if (m1 <= 0) L = -CL;
        else if (m0 <= 0) L = CL;
        else L = std::max(-CL, std::min(CL, std::log(m1) - std::log(m0)));
        c2v[G.re[s0 + t]] = (float)L;
      }
    }
    for (long v = 0; v < G.nv; ++v) {
      double tot = prior;
      const int K = (int)(G.voff[v + 1] - G.voff[v]); const size_t b0 = (size_t)G.voff[v];
      for (int t = 0; t < K; ++t) tot += c2v[b0 + t];
      for (int t = 0; t < K; ++t) {
        double e = std::max(-CL, std::min(CL, tot - c2v[b0 + t]));
        double q = 1.0 / (1.0 + std::exp(-e));
        size_t id = b0 + t;
        q2c[id] = (float)(P.sw_bp_damp > 0 ? P.sw_bp_damp * q2c[id] + (1 - P.sw_bp_damp) * q : q);
      }
    }
  }
  // row marginals mod 2Q
  llr.assign(l, 0.0);
  std::vector<double> d(Q2), nd(Q2);
  for (long j = 0; j < l; ++j) {
    d = pq2c[rcls[j]];
    for (int64_t e = G.rs[j]; e < G.rs[j + 1]; ++e) {
      double q = q2c[G.re[e]], mx = 0;
      for (int i = 0; i < Q2; ++i) { nd[i] = d[i] * (1 - q) + d[(i + Q2 - 1) % Q2] * q; mx = std::max(mx, nd[i]); }
      for (int i = 0; i < Q2; ++i) d[i] = nd[i] / mx;
    }
    int t0 = wQ[j], t1 = wQ[j] + Q;  // the two values of y mod 2Q consistent with y mod Q
    int a0 = ((M1B[j] - t0) % Q2 + Q2) % Q2;
    double pb1 = ((a0 >> p) & 1) ? d[t0] : d[t1];  // P(bit p of M1_A = 1), up to normalisation
    double pb0 = ((a0 >> p) & 1) ? d[t1] : d[t0];
    double L = (pb0 <= 0 && pb1 <= 0) ? 0 : (pb1 <= 0 ? CL : (pb0 <= 0 ? -CL : std::log(pb0 / pb1)));
    llr[j] = std::max(-CL, std::min(CL, L));
  }
}

static SWStats sw_first_message(const Params &P, const std::vector<int32_t> &M1A,
                                const std::vector<int32_t> &M1B, double mu_b, double mu_a,
                                uint64_t seed, const Instance &I) {
  SWStats S;
  const long n = (long)M1A.size();
  BobGraph G;
  if (P.sw_bp) build_bob_graph(I, G);
  // public row classes (rowsplit: two blocks with their own per-row mass; otherwise one class)
  std::vector<int> rcls(n, 0);
  std::vector<double> mua_c{mu_a}, mub_c{mu_b};
  if (P.rs_a > 0) {
    const long L1 = rs_L1(P);
    std::vector<double> mass = row_edge_mass(P);
    mua_c = {P.dA * mass[0], P.dA * mass[n - 1]};
    mub_c = {P.dB * mass[0], P.dB * mass[n - 1]};
    for (long j = L1; j < n; ++j) rcls[j] = 1;
  }
  std::vector<std::map<int, double>> pmfc;
  for (size_t c = 0; c < mua_c.size(); ++c) pmfc.push_back(skellam_pmf(mub_c[c], mua_c[c], 1e-15));
  std::vector<double> cfrac(mua_c.size(), 0.0);
  for (long j = 0; j < n; ++j) cfrac[rcls[j]] += 1.0 / n;
  // (pmfc[0] is Alice's model with one class: it sets her syndrome rates)
  S.bits = (double)n + 32;  // plane 0 raw + header
  S.plane_bits[0] = S.bits;
  // honest: Bob's priors use his own model. With sw_p0 he re-estimates d from the parity plane he has
  // just received (y mod 2 = (M1_B - M1_A) mod 2, Bob holds M1_B); otherwise he uses Alice's dhat1.
  // round4: per-class models (rowsplit) are refused under honest est=1, so the honest branch is single-class.
  auto pmfBc = pmfc;
  std::vector<double> mua_bob_c = mua_c;
  double dB_bob = (double)P.dB;  // round3 / honest oracle: the true dB
  if (P.honest && P.est) {
    const double delta = (double)(P.dB - P.dA);  // |B| - |A|, exchanged
    dB_bob = std::max(0.5, (P.d1 + delta) / 2);   // Alice's dhat1 (from l and the header)
    if (P.sw_p0) {
      std::vector<int32_t> yv(n);
      for (long j = 0; j < n; ++j) yv[j] = M1B[j] - M1A[j];
      double dh = mle_d_mod(yv, 2, P.kavg, n, delta, std::max(1.0, std::fabs(delta)), (double)I.N * 2);
      S.d_p0 = dh;
      double mb = std::max(1e-9, P.kavg * (dh + delta) / 2 / n), ma = std::max(1e-9, P.kavg * (dh - delta) / 2 / n);
      pmfBc = {skellam_pmf(mb, ma, 1e-15)};
      mua_bob_c = {ma};
      dB_bob = std::max(0.5, (dh + delta) / 2);
    }
  }
  g_sw_list_tests = g_sw_list_rescues = 0;
  g_sw_verbose = P.verbose > 1;
  Rng rng(seed);
  const int top = P.sw_q == 4 ? 1 : 2;  // highest SW-coded plane
  for (int p = 1; p <= top; ++p) {
    const int m2 = 1 << p;
    std::vector<uint8_t> beta(n), base(n);
    std::vector<double> prior(n);
    for (long j = 0; j < n; ++j) {
      beta[j] = (M1A[j] >> p) & 1;
      int low = M1A[j] & (m2 - 1);  // known to Bob from planes < p
      double p0 = 0, p1 = 0;
      for (auto &kv : pmfBc[rcls[j]]) {
        int a = M1B[j] - kv.first;  // candidate M1_A
        if (a < 0 || (a & (m2 - 1)) != low) continue;
        if ((a >> p) & 1) p1 += kv.second; else p0 += kv.second;
      }
      double L = (p0 <= 0 && p1 <= 0) ? 0 : (p1 <= 0 ? 30 : (p0 <= 0 ? -30 : std::log(p0 / p1)));
      prior[j] = std::max(-P.sw_clamp, std::min(P.sw_clamp, L));
    }
    if (P.sw_bp & (1 << (p - 1))) {
      std::vector<int> wQ(n);
      for (long j = 0; j < n; ++j) wQ[j] = ((M1B[j] - (M1A[j] & (m2 - 1))) % m2 + m2) % m2;  // y mod 2^p, known to Bob
      std::vector<double> eb;
      double pi = std::min(0.5, dB_bob / std::max(1L, G.nv));
      bob_elem_bp(P, G, M1B, wQ, p, mua_bob_c, rcls, pi, eb);
      for (long j = 0; j < n; ++j)
        prior[j] = std::max(-P.sw_clamp, std::min(P.sw_clamp, P.sw_bp_mix * eb[j] + (1 - P.sw_bp_mix) * prior[j]));
    }
    double H = 0;  // public per-row plane entropy (class-weighted mean; = plane_entropy(pmf, p) with one class)
    if (pmfc.size() == 1) H = plane_entropy(pmfc[0], p);
    else for (size_t c = 0; c < pmfc.size(); ++c) H += cfrac[c] * plane_entropy(pmfc[c], p);
    {  // diagnostics: model entropy, cross-entropy of the priors used against the truth, Bob's own estimate
      double hx = 0, hs = 0;
      for (long j = 0; j < n; ++j) {
        double p1 = 1.0 / (1.0 + std::exp(prior[j]));  // P(bit = 1)
        double pt = beta[j] ? p1 : 1 - p1;
        hx -= std::log2(std::max(pt, 1e-300));
        hs += bin_entropy(p1);
      }
      S.Hmodel[p] = H; S.Hx[p] = hx / n; S.Hself[p] = hs / n;
    }
    double alpha = (p == 2 && P.sw_alpha2 > 0) ? P.sw_alpha2 : P.sw_alpha;
    long m = (long)std::ceil(alpha * H * n + P.sw_beta);
    m = std::max(8L, std::min(m, n));
    S.m0[p] = m;
    // near-regular construction: dv sockets per variable, shuffled, dealt round-robin to checks
    std::vector<std::vector<int32_t>> rows(m);
    {
      std::vector<int32_t> sock;
      sock.reserve((size_t)n * P.sw_dv);
      for (long j = 0; j < n; ++j) {
        // variable degree: dv, or 2 with prob sw_f2, or sw_dmax with prob sw_fh (public seed)
        double u = (double)(mix(seed ^ (uint64_t)(j * 7919 + p)) >> 11) / 9007199254740992.0;
        double f2 = (p == 2 && P.sw_f2b >= 0) ? P.sw_f2b : P.sw_f2, fh = (p == 2 && P.sw_fhb >= 0) ? P.sw_fhb : P.sw_fh;
        int dvp = (p == 2 && P.sw_dv2 > 0) ? P.sw_dv2 : P.sw_dv, dmx = (p == 2 && P.sw_dmax2 > 0) ? P.sw_dmax2 : P.sw_dmax;
        int dv = u < f2 ? 2 : (u < f2 + fh ? dmx : dvp);
        for (int t = 0; t < dv; ++t) sock.push_back((int32_t)j);
      }
      for (size_t i = sock.size(); i > 1; --i) std::swap(sock[i - 1], sock[rng.below(i)]);
      for (size_t i = 0; i < sock.size(); ++i) {
        auto &r = rows[i % m];
        if (std::find(r.begin(), r.end(), sock[i]) == r.end()) r.push_back(sock[i]);
      }
      if (P.sw_nodup) {
        // combined: remove weight-2 codewords from the (public) construction. Two variables with
        // the same check set of size <= 2 can be flipped together without changing the syndrome,
        // and random incremental checks only rarely hit them, so BP + NACKs could loop on such a
        // pair for many rounds. Give every degree-1 variable a second check and move one socket
        // of each duplicate to a fresh random check (same public seed, so Alice builds the same code).
        Rng rr(seed ^ (0xD0D0ULL + (uint64_t)p));
        for (int pass = 0; pass < 20; ++pass) {
          std::vector<std::vector<int32_t>> vr(n);
          for (long i = 0; i < m; ++i) for (int32_t v : rows[i]) vr[v].push_back((int32_t)i);
          std::set<std::pair<int32_t, int32_t>> seen;
          bool changed = false;
          for (long j = 0; j < n; ++j) {
            auto &c = vr[j];
            if (c.size() > 2) continue;
            auto fresh = [&]() {
              int32_t x;
              do x = (int32_t)rr.below(m); while (std::find(c.begin(), c.end(), x) != c.end());
              return x;
            };
            if (c.size() == 1) { int32_t x = fresh(); rows[x].push_back((int32_t)j); c.push_back(x); changed = true; }
            std::pair<int32_t, int32_t> key{std::min(c[0], c[1]), std::max(c[0], c[1])};
            if (seen.count(key)) {
              int32_t x = fresh();
              auto &old = rows[c[1]];
              old.erase(std::find(old.begin(), old.end(), (int32_t)j));
              rows[x].push_back((int32_t)j);
              c[1] = x;
              changed = true;
              key = {std::min(c[0], c[1]), std::max(c[0], c[1])};
            }
            seen.insert(key);
          }
          if (!changed) break;
        }
      }
    }
    auto syndrome = [&](const std::vector<int32_t> &r) {
      uint8_t x = 0;
      for (int32_t v : r) x ^= beta[v];
      return x;
    };
    std::vector<uint8_t> syn(m);
    for (long i = 0; i < m; ++i) syn[i] = syndrome(rows[i]);
    S.bits += (double)m + 32 + P.sw_list;  // syndrome + plane hash (32 + list bits)
    S.plane_bits[p] += (double)m + 32 + P.sw_list;
    int tries = 0;
    while (!ldpc_sw_decode(n, rows, syn, prior, beta, P.sw_iters, P.sw_list, P.sw_list_thr)) {
      if (P.verbose > 1)
        fprintf(stderr, "  sw plane %d try %d FAIL: m=%zu syndrome_sat=%d wrong_bits=%ld max|prior| of wrong=%.1f list: reason=%d u=%ld d=%ld\n",
                p, tries, rows.size(), (int)g_sw_diag_sat, g_sw_diag_nerr, g_sw_diag_maxprior, g_sw_list_reason, g_sw_list_u, g_sw_list_d);
      if (++tries > 40 || (long)rows.size() >= 2 * n) { S.ok = false; return S; }
      long add = std::max(8L, (long)std::ceil(P.sw_inc * std::pow(P.sw_grow, tries - 1) * n));
      long deg = std::max(2L, (long)std::lround((double)P.sw_dv * n / rows.size()));
      for (long a = 0; a < add; ++a) {
        std::vector<int32_t> r;
        while ((long)r.size() < deg) {
          int32_t v = (int32_t)rng.below(n);
          if (std::find(r.begin(), r.end(), v) == r.end()) r.push_back(v);
        }
        rows.push_back(r);
        syn.push_back(syndrome(r));
      }
      S.bits += 1 + (double)add;  // NACK + extra syndrome bits
      S.plane_bits[p] += 1 + (double)add;
      S.extra_msgs += 2;
      S.increments++;
      S.inc_plane[p]++;
    }
    if (P.verbose > 1)
      fprintf(stderr, "  sw plane %d: H=%.4f m0=%ld m=%zu (%.4f bits/row) increments=%d\n", p, H, m,
              rows.size(), (double)rows.size() / n, tries);
  }
  S.list_tests = g_sw_list_tests; S.list_rescues = g_sw_list_rescues;
  return S;
}

// ----------------------------------------------------------------------------- r1sw (this directory)
// Bob's first residual r1 coded with Alice's side information. Alice's view of r1 is
//   w_j = -r1_j = sum_{v in A, row j} x_v - N_j  (mod 8),
// x_v = 1 for her unique elements (and for the common elements Bob falsely committed), N_j = Bob's
// undecoded uniques (Poisson). Alice knows A and the public matrix, so the k-structure of her own
// candidates is side information about r1 that the iid rANS / context coder cannot use.
// Bob sends, for each bit plane p of a_j = w_j mod 8, the syndrome of a binary LDPC code (rate
// r1_a[p] * H_p, where H_p is the empirical iid conditional entropy of plane p, which Bob computes
// from r1) + an r1_hash-bit plane hash, plus a header (Alice's exact noise mass T: 24 bits; three
// syndrome lengths: 48 bits; selector: 3 bits). Alice decodes with ONE factor graph: her candidate
// variables x_v (prior d_A / |A|), row factors F_j (cyclic mod 8 sum minus Poisson noise, as in the
// BP decoder, but with an unknown row value a_j instead of an observed w_j), and the three planes'
// syndrome checks on the bits of a_j. Messages: F_j -> x_v uses the syndrome side's belief rho_j(a)
// about a_j; F_j -> a_j is the distribution PF_j(a) of the row sum; each plane's bit node gets the
// channel LLR from PF_j and the other planes' check messages. After an attempt each plane whose
// syndrome is satisfied and whose hash matches is fixed; for the others Alice sends a NACK (3-bit
// plane mask) and Bob appends r1_inc * l fresh checks per failing plane (2 messages per NACK). After
// r1_tries NACKs (or when the syndromes would exceed the raw cost) the failing planes are sent raw.
// When Alice holds r1 exactly the protocol continues unchanged. Everything sent is counted.
struct R1Stats {
  double bits = 0, raw_bits = 0;
  int extra_msgs = 0, nacks = 0;
  long iters = 0;
  double plane_bits[3] = {0, 0, 0};
  long m0[3] = {0, 0, 0}, mfin[3] = {0, 0, 0};
  double Hemp[3] = {0, 0, 0};
  bool fallback = false;
  int raw_planes = 0;
  double genie_noise_bits = 0, genie_set_bits = 0;
  long list_rescues = 0;
  double dope_bits = 0;
};

static std::vector<std::vector<int32_t>> r1_build_ldpc(const Params &P, long n, long m, uint64_t seed,
                                                       int p, Rng &rng) {
  // same near-regular construction as the SW first message (with the r1_* degree parameters)
  std::vector<std::vector<int32_t>> rows(m);
  std::vector<int32_t> sock;
  sock.reserve((size_t)n * P.r1_dv);
  for (long j = 0; j < n; ++j) {
    double u = (double)(mix(seed ^ (uint64_t)(j * 7919 + p)) >> 11) / 9007199254740992.0;
    int dv = u < P.r1_f2 ? 2 : (u < P.r1_f2 + P.r1_fh ? P.r1_dmax : P.r1_dv);
    for (int t = 0; t < dv; ++t) sock.push_back((int32_t)j);
  }
  for (size_t i = sock.size(); i > 1; --i) std::swap(sock[i - 1], sock[rng.below(i)]);
  for (size_t i = 0; i < sock.size(); ++i) {
    auto &r = rows[i % m];
    if (std::find(r.begin(), r.end(), sock[i]) == r.end()) r.push_back(sock[i]);
  }
  if (P.r1_nodup) {
    Rng rr(seed ^ (0xD0D0ULL + (uint64_t)p));
    for (int pass = 0; pass < 20; ++pass) {
      std::vector<std::vector<int32_t>> vr(n);
      for (long i = 0; i < m; ++i) for (int32_t v : rows[i]) vr[v].push_back((int32_t)i);
      std::set<std::pair<int32_t, int32_t>> seen;
      bool changed = false;
      for (long j = 0; j < n; ++j) {
        auto &c = vr[j];
        if (c.size() > 2) continue;
        if (c.empty()) continue;
        auto fresh = [&]() {
          int32_t x;
          do x = (int32_t)rr.below(m); while (std::find(c.begin(), c.end(), x) != c.end());
          return x;
        };
        if (c.size() == 1) {
          if (m < 2) continue;
          int32_t x = fresh(); rows[x].push_back((int32_t)j); c.push_back(x); changed = true;
        }
        std::pair<int32_t, int32_t> key{std::min(c[0], c[1]), std::max(c[0], c[1])};
        if (seen.count(key) && m > 2) {
          int32_t x = fresh();
          auto &old = rows[c[1]];
          old.erase(std::find(old.begin(), old.end(), (int32_t)j));
          rows[x].push_back((int32_t)j);
          c[1] = x;
          changed = true;
          key = {std::min(c[0], c[1]), std::max(c[0], c[1])};
        }
        seen.insert(key);
      }
      if (!changed) break;
    }
  }
  return rows;
}

// A: Alice's party (decoder state untouched unless r1_warm). alice_pos: ground truth (diagnostics
// only): 1 for Alice's candidates that really are -1 entries of r1 (her uniques + Bob's false commits).
static R1Stats r1_sw_code(const Params &P, BPParty &A, const Instance &I, double raw_bits,
                          const std::vector<uint8_t> &alice_pos, uint64_t seed) {
  R1Stats S;
  S.raw_bits = raw_bits;
  const long l = I.l;
  const int K = A.k(), Q = 8;
  const double CL = 30.0;
  std::vector<int32_t> w;
  A.view(w);  // = -r1 (Alice has no commitments yet)
  std::vector<uint8_t> a(l);
  for (long j = 0; j < l; ++j) a[j] = (uint8_t)(((w[j] % Q) + Q) % Q);
  // ---- doping: rows j < nd are sent exactly (context-adaptive coder, no context), so that the
  // joint decoder has a start; the syndromes cover rows nd..l-1 only
  const long nd = std::min(l, std::max(0L, (long)std::llround(P.r1_dope * l))), nr = l - nd;
  // ---- Bob: empirical iid plane entropies H(bit p | bits < p) of the syndrome-coded rows
  {
    std::vector<double> cnt(Q, 0.0);
    for (long j = nd; j < l; ++j) cnt[a[j]] += 1;
    for (int p = 0; p < 3; ++p) {
      int lo = 1 << p;
      double H = 0;
      for (int r = 0; r < lo; ++r) {
        double c0 = 0, c1 = 0;
        for (int x = 0; x < Q; ++x)
          if ((x & (lo - 1)) == r) { if ((x >> p) & 1) c1 += cnt[x]; else c0 += cnt[x]; }
        if (c0 + c1 > 0) H += (c0 + c1) * bin_entropy(c0 / (c0 + c1));
      }
      S.Hemp[p] = nr > 0 ? H / nr : 0;
    }
  }
  // ---- genie diagnostics (ground truth, never used by the decoder): H(r1 | Alice's true x) + log2 C(|A|, |x|)
  {
    long npos = 0;
    std::vector<int> s(l, 0);
    for (long v = 0; v < (long)A.elems.size(); ++v)
      if (alice_pos[v]) { ++npos; for (int t = 0; t < K; ++t) s[A.row_of(v, t)]++; }
    std::map<std::pair<int, int>, double> joint;
    std::map<int, double> marg;
    for (long j = 0; j < l; ++j) { int c = std::min(s[j], 6); joint[{c, a[j]}] += 1; marg[c] += 1; }
    double H = 0;
    for (auto &kv : joint) H -= kv.second * std::log2(kv.second / marg[kv.first.first]);
    S.genie_noise_bits = H;
    double nA = (double)A.elems.size();
    S.genie_set_bits = (std::lgamma(nA + 1) - std::lgamma(npos + 1.0) - std::lgamma(nA - npos + 1)) / std::log(2.0);
    if (P.verbose) {
      std::map<int, long> h;
      std::vector<int32_t> cl(l);
      for (long j = 0; j < l; ++j) { int c = -center_mod(a[j], Q); h[c]++; cl[j] = std::min(c, 0); }
      std::vector<int32_t> full(l);
      for (long j = 0; j < l; ++j) full[j] = -center_mod(a[j], Q);
      fprintf(stderr, "  r1 histogram:");
      for (auto &kv : h) fprintf(stderr, " %d:%ld", kv.first, kv.second);
      fprintf(stderr, "  ctx(r1) %.0f  ctx(min(r1,0)) %.0f\n", ctx_bits(full, nullptr, nullptr, Q), ctx_bits(cl, nullptr, nullptr, Q));
    }
  }
  // ---- Alice's exact noise mass (jointdec rule) from the header T = k d_A - sum of centred residues
  double sw = 0;
  for (long j = 0; j < l; ++j) sw += center_mod(a[j], Q);
  const double T = std::max(0.0, (double)K * A.d_own - sw);
  std::vector<double> mass = row_edge_mass(P);
  std::vector<double> pois((size_t)l * Q, 0.0);
  for (long j = 0; j < l; ++j) {
    double mu = std::max(std::max(1e-4, P.noise_floor), mass[j] * T / K);
    int nq = (int)std::ceil(mu + 8 * std::sqrt(mu) + 6);
    for (int x = 0; x <= nq; ++x)
      pois[(size_t)j * Q + (((-x) % Q) + Q) % Q] +=
          std::exp(-mu + (x ? x * std::log(std::max(mu, 1e-300)) : 0.0) - std::lgamma(x + 1.0));
  }
  S.bits = 24 + 48 + 3;  // T, three syndrome lengths, coder selector
  if (nd > 0) {
    std::vector<int32_t> sub(w.begin(), w.begin() + nd);
    S.dope_bits = ctx_bits(sub, nullptr, nullptr, Q) + 14;  // + 14 bits: nd
    S.bits += S.dope_bits;
  }
  // ---- planes
  Rng rng(seed);
  std::vector<std::vector<std::vector<int32_t>>> rows(3);
  std::vector<std::vector<uint8_t>> syn(3), truth(3);
  std::vector<std::vector<std::vector<double>>> c2b(3);
  std::vector<std::vector<double>> ext(3, std::vector<double>(l, 0.0)), chan(3, std::vector<double>(l, 0.0));
  bool known[3] = {false, false, false};
  auto syndrome_of = [&](int p, const std::vector<int32_t> &r) {
    uint8_t x = 0;
    for (int32_t v : r) x ^= truth[p][v];
    return x;
  };
  for (int p = 0; p < 3; ++p) {
    truth[p].resize(l);
    for (long j = 0; j < l; ++j) truth[p][j] = (a[j] >> p) & 1;
    for (long j = 0; j < nd; ++j) ext[p][j] = truth[p][j] ? -CL : CL;  // doped rows are known
    long m = (long)std::ceil(P.r1_a[p] * S.Hemp[p] * nr);
    m = std::max(8L, m);
    if (m >= nr) {  // a plane sent raw
      known[p] = true;
      S.raw_planes++;
      S.bits += (double)nr;
      S.plane_bits[p] += (double)nr;
      S.m0[p] = S.mfin[p] = nr;
      for (long j = 0; j < l; ++j) ext[p][j] = truth[p][j] ? -CL : CL;
      continue;
    }
    rows[p] = r1_build_ldpc(P, nr, m, seed ^ 0x9191ULL, p, rng);
    for (auto &r : rows[p]) for (auto &v : r) v += (int32_t)nd;  // LDPC variables = rows nd..l-1
    syn[p].resize(m);
    for (long i = 0; i < m; ++i) syn[p][i] = syndrome_of(p, rows[p][i]);
    c2b[p].resize(m);
    for (long i = 0; i < m; ++i) c2b[p][i].assign(rows[p][i].size(), 0.0);
    S.m0[p] = m;
    S.bits += (double)m + P.r1_hash + P.r1_list;
    S.plane_bits[p] += (double)m + P.r1_hash + P.r1_list;
  }
  // ---- joint BP state (separate from Alice's decoder state)
  const long n = (long)A.elems.size();
  const double pi = std::min(0.5, std::max(1e-9, (double)A.d_own / n));
  const double prior = std::log(pi / (1 - pi));
  std::vector<float> q2c((size_t)n * K, (float)pi), c2v((size_t)n * K, 0.f);
  std::vector<double> PF((size_t)l * Q, 1.0 / Q);
  std::vector<uint8_t> ahat(l, 0);
  std::vector<double> pre, bet;
  auto lam = [&](int p, long j, int x) {  // P(bit p of x | plane p's check messages)
    double e = ext[p][j];
    double p0 = 1.0 / (1.0 + std::exp(-e));
    return ((x >> p) & 1) ? 1.0 - p0 : p0;
  };
  auto unsat_of = [&](int p) {
    long u = 0;
    for (size_t i = 0; i < rows[p].size(); ++i) {
      uint8_t x = syn[p][i];
      for (int32_t v : rows[p][i]) x ^= (ahat[v] >> p) & 1;
      u += x;
    }
    return u;
  };
  int tries = 0;
  while (true) {
    long best_unsat = LONG_MAX;
    int since = 0, it = 0;
    for (; it < P.r1_iters; ++it) {
      // (1) row factors: F_j -> x_v and F_j -> a_j
      for (long j = 0; j < l; ++j) {
        int64_t s0 = A.row_start[j], s1 = A.row_start[j + 1];
        long deg = (long)(s1 - s0);
        double rho[8];
        for (int x = 0; x < Q; ++x) rho[x] = lam(0, j, x) * lam(1, j, x) * lam(2, j, x);
        pre.assign((size_t)(deg + 1) * Q, 0.0);
        bet.assign((size_t)(deg + 1) * Q, 0.0);
        for (int i = 0; i < Q; ++i) pre[i] = pois[(size_t)j * Q + i];
        for (long t = 0; t < deg; ++t) {
          double q = q2c[A.row_edges[s0 + t]];
          const double *c = &pre[t * Q];
          double *nx = &pre[(t + 1) * Q], mx = 0;
          for (int i = 0; i < Q; ++i) { nx[i] = c[i] * (1 - q) + c[(i + Q - 1) % Q] * q; mx = std::max(mx, nx[i]); }
          if (mx > 0) for (int i = 0; i < Q; ++i) nx[i] /= mx;
        }
        {
          double sum = 0;
          for (int i = 0; i < Q; ++i) sum += pre[(size_t)deg * Q + i];
          for (int i = 0; i < Q; ++i) PF[(size_t)j * Q + i] = sum > 0 ? pre[(size_t)deg * Q + i] / sum : 1.0 / Q;
        }
        {
          double mx = 0;
          for (int i = 0; i < Q; ++i) mx = std::max(mx, rho[i]);
          for (int i = 0; i < Q; ++i) bet[(size_t)deg * Q + i] = mx > 0 ? rho[i] / mx : 1.0;
        }
        for (long t = deg - 1; t >= 0; --t) {
          double q = q2c[A.row_edges[s0 + t]];
          const double *c = &bet[(t + 1) * Q];
          double *nx = &bet[t * Q], mx = 0;
          for (int i = 0; i < Q; ++i) { nx[i] = c[i] * (1 - q) + c[(i + 1) % Q] * q; mx = std::max(mx, nx[i]); }
          if (mx > 0) for (int i = 0; i < Q; ++i) nx[i] /= mx;
        }
        for (long t = 0; t < deg; ++t) {
          const double *Ap = &pre[t * Q], *Bp = &bet[(t + 1) * Q];
          double m0 = 0, m1 = 0;
          for (int i = 0; i < Q; ++i) { m0 += Ap[i] * Bp[i]; m1 += Ap[i] * Bp[(i + 1) % Q]; }
          double L;
          if (m1 <= 0 && m0 <= 0) L = 0;
          else if (m1 <= 0) L = -CL;
          else if (m0 <= 0) L = CL;
          else L = std::max(-CL, std::min(CL, std::log(m1) - std::log(m0)));
          c2v[A.row_edges[s0 + t]] = (float)L;
        }
      }
      // (2) Alice's variables
      for (long v = 0; v < n; ++v) {
        double s = prior;
        for (int t = 0; t < K; ++t) s += c2v[(size_t)v * K + t];
        for (int t = 0; t < K; ++t) {
          double pr = 1.0 / (1.0 + std::exp(-(s - c2v[(size_t)v * K + t])));
          float &q = q2c[(size_t)v * K + t];
          q = (float)(P.r1_damp * q + (1 - P.r1_damp) * pr);
        }
      }
      // (3) channel LLRs of the plane bits, (4) syndrome checks
      for (int sweep = 0; sweep < P.r1_inner; ++sweep) {
        for (long j = 0; j < l; ++j) {
          const double *pf = &PF[(size_t)j * Q];
          double lm[3][8];
          for (int p = 0; p < 3; ++p) for (int x = 0; x < Q; ++x) lm[p][x] = lam(p, j, x);
          for (int p = 0; p < 3; ++p) {
            if (known[p]) continue;
            double n0 = 0, n1 = 0;
            for (int x = 0; x < Q; ++x) {
              double b = pf[x];
              for (int pp = 0; pp < 3; ++pp) if (pp != p) b *= lm[pp][x];
              if ((x >> p) & 1) n1 += b; else n0 += b;
            }
            double L = (n0 <= 0 && n1 <= 0) ? 0 : (n1 <= 0 ? CL : (n0 <= 0 ? -CL : std::log(n0 / n1)));
            chan[p][j] = std::max(-CL, std::min(CL, L));
          }
        }
        for (int p = 0; p < 3; ++p) {
          if (known[p]) continue;
          std::vector<double> tv;
          for (size_t i = 0; i < rows[p].size(); ++i) {
            const auto &r = rows[p][i];
            const long d = (long)r.size();
            tv.assign(d, 0.0);
            double prod = 1.0;
            int zeros = 0;
            for (long t = 0; t < d; ++t) {
              double v2c = chan[p][r[t]] + ext[p][r[t]] - c2b[p][i][t];
              v2c = std::max(-CL, std::min(CL, v2c));
              tv[t] = std::tanh(v2c / 2);
              if (std::fabs(tv[t]) < 1e-12) ++zeros; else prod *= tv[t];
            }
            for (long t = 0; t < d; ++t) {
              double ex;
              if (zeros == 0) ex = prod / tv[t];
              else if (zeros == 1 && std::fabs(tv[t]) < 1e-12) ex = prod;
              else ex = 0;
              ex = std::max(-0.999999999, std::min(0.999999999, ex));
              double msg = 2 * std::atanh(ex);
              c2b[p][i][t] = syn[p][i] ? -msg : msg;
            }
          }
          std::fill(ext[p].begin() + nd, ext[p].end(), 0.0);
          for (size_t i = 0; i < rows[p].size(); ++i)
            for (size_t t = 0; t < rows[p][i].size(); ++t) ext[p][rows[p][i][t]] += c2b[p][i][t];
          for (long j = 0; j < l; ++j) ext[p][j] = std::max(-CL, std::min(CL, ext[p][j]));
        }
      }
      // (5) hard decision on a_j and syndrome test
      for (long j = 0; j < l; ++j) {
        const double *pf = &PF[(size_t)j * Q];
        double bestv = -1;
        int bx = 0;
        for (int x = 0; x < Q; ++x) {
          double b = pf[x] * lam(0, j, x) * lam(1, j, x) * lam(2, j, x);
          if (b > bestv) { bestv = b; bx = x; }
        }
        ahat[j] = (uint8_t)bx;
      }
      long unsat = 0;
      for (int p = 0; p < 3; ++p) if (!known[p]) unsat += unsat_of(p);
      if (P.verbose > 1 && (it % 10 == 0 || unsat == 0)) {
        // diagnostics only (truth): wrong bits per plane, Alice's set posterior
        long wb[3] = {0, 0, 0}, us[3] = {0, 0, 0}, tp = 0, fp = 0;
        for (long j = 0; j < l; ++j) for (int p = 0; p < 3; ++p) wb[p] += ((ahat[j] >> p) & 1) != truth[p][j];
        for (int p = 0; p < 3; ++p) if (!known[p]) us[p] = unsat_of(p);
        for (long v = 0; v < n; ++v) {
          double s = prior;
          for (int t = 0; t < K; ++t) s += c2v[(size_t)v * K + t];
          if (s > 0) { if (alice_pos[v]) ++tp; else ++fp; }
        }
        fprintf(stderr, "    r1 try %d it %d: unsat %ld/%ld/%ld wrong %ld/%ld/%ld  set TP %ld FP %ld\n", tries, it,
                us[0], us[1], us[2], wb[0], wb[1], wb[2], tp, fp);
      }
      if (unsat == 0) { ++it; break; }
      if (unsat < best_unsat) { best_unsat = unsat; since = 0; }
      else if (++since >= P.r1_stall) { ++it; break; }
    }
    S.iters += it;
    // per-plane hash test (emulated by equality with the truth, false accept 2^-r1_hash)
    int fail_mask = 0;
    for (int p = 0; p < 3; ++p) {
      if (known[p]) continue;
      std::vector<uint8_t> hb(l);
      for (long j = 0; j < l; ++j) hb[j] = (ahat[j] >> p) & 1;
      bool ok = unsat_of(p) == 0 && hb == truth[p];
      if (!ok && P.r1_list > 0) {
        std::vector<double> tl(l);
        for (long j = 0; j < l; ++j) tl[j] = chan[p][j] + ext[p][j];
        long tests = 0;
        if (sw_list_decode(l, rows[p], syn[p], tl, hb, truth[p], P.r1_list, P.r1_list_thr, tests)) {
          ok = true;
          S.list_rescues++;
        }
      }
      if (ok) {
        known[p] = true;
        for (long j = 0; j < l; ++j) ext[p][j] = truth[p][j] ? -CL : CL;
      } else fail_mask |= 1 << p;
    }
    if (!fail_mask) break;
    // NACK (3-bit plane mask) + increments, or fall back to raw planes
    S.bits += 3;
    S.extra_msgs += 2;
    S.nacks++;
    double add_bits = 0;
    for (int p = 0; p < 3; ++p) if (fail_mask >> p & 1) add_bits += std::ceil(P.r1_inc * nr);
    if (++tries > P.r1_tries || S.bits + add_bits >= 2 * raw_bits) {
      S.fallback = true;
      for (int p = 0; p < 3; ++p)
        if (fail_mask >> p & 1) { S.bits += (double)nr; S.plane_bits[p] += (double)nr + 3; known[p] = true; }
      break;
    }
    for (int p = 0; p < 3; ++p) {
      if (!(fail_mask >> p & 1)) continue;
      long add = (long)std::ceil(P.r1_inc * nr);
      long deg = std::max(2L, (long)std::lround((double)P.r1_dv * nr / rows[p].size()));
      for (long q = 0; q < add; ++q) {
        std::vector<int32_t> r;
        while ((long)r.size() < deg) {
          int32_t v = (int32_t)(nd + (long)rng.below(nr));
          if (std::find(r.begin(), r.end(), v) == r.end()) r.push_back(v);
        }
        syn[p].push_back(syndrome_of(p, r));
        c2b[p].push_back(std::vector<double>(r.size(), 0.0));
        rows[p].push_back(r);
      }
      S.bits += (double)add;
      S.plane_bits[p] += (double)add + 3;
    }
  }
  for (int p = 0; p < 3; ++p) S.mfin[p] = rows[p].empty() ? S.m0[p] : (long)rows[p].size();
  if (P.r1_warm) {
    for (size_t e = 0; e < q2c.size(); ++e) A.q2c[e] = q2c[e];
  }
  return S;
}

struct MsgRec {
  int round = 0, sender = 0, coder = 0;  // coder: 0 global Skellam, 1 block-adaptive, 2 block diff
  double res = 0, res_global = 0, fing = 0, resolve = 0, hdr = 0, ver = 0;
  long nnz = 0, n_new = 0, d_sender = 0;
};
struct Result {
  // honest additions (bits NOT in total_best(); the driver adds them)
  double h_first_hdr = 0, h_r1_hdr = 0, h_abort_bits = 0;
  double d_p0 = -1, d2 = -1, dA_dec = 0, dB_dec = 0;
  bool aborted = false;
  double fm_Hmodel[3] = {0, 0, 0}, fm_Hx[3] = {0, 0, 0}, fm_Hself[3] = {0, 0, 0}, fm_m0[3] = {0, 0, 0};  // firstmsg
  // irregular diagnostics (ground truth, never used by a party): per degree d, after each party's FIRST decode:
  // own true uniques of degree d, how many committed, false commits of degree d
  long dg_n[2][16] = {{0}}, dg_tp[2][16] = {{0}}, dg_fp[2][16] = {{0}};
  // later additions
  double r1_res = 0;
  long pq = 0, pq_true = 0, pre_no = 0, end_skips = 0, maybes = 0, confirm_msgs = 0;
  double pool = 0;
  int sw_msgs = 0;
  // combined_bt additions
  double r1_bits = 0, r2_bits = 0;
  // r1sw additions
  double r1_raw = 0;
  R1Stats r1s;
  long clip_rows = 0, clip_sum = 0, clip_msgs = 0;
  long bt_added = 0, bt_removed = 0, bt_filtered = 0, bt_dfs = 0, floated = 0;
  // combined (fp=sa) additions
  double verify_bits = 0, ovf_bits = 0;
  long suspects = 0, pairs_found = 0, pairs_left = 0, pairs_at_end = 0;
  long missed = 0, missed_naive = 0, ovf_rows = 0, max_SA = 0, sa_checks = 0, sa_mismatch = 0;
  int verify_msgs = 0, continued = 0;
  bool silent = false, detected_by_hash = false;
  double sw_plane_bits[3] = {0, 0, 0};
  int sw_inc_plane[3] = {0, 0, 0};
  long sw_list_tests = 0, sw_list_rescues = 0;
  bool success = false, zero = false, hash_fail = false;
  int rounds = 0;
  double first_bits = 0, residual_bits = 0, residual_block_bits = 0, residual_best_bits = 0;
  double finger_bits = 0, resolve_bits = 0;
  double check_bits = 0, hdr_bits = 0, final_bits = 0, hash_bits = 0;  // costlayer additions
  long reverted = 0, check_hits = 0;
  int sw_increments = 0;
  bool sw_fail = false;
  long bp_iters = 0;
  double secs = 0;
  std::vector<MsgRec> msgs;
  double total_best() const {
    return first_bits + residual_best_bits + finger_bits + resolve_bits + check_bits + hdr_bits +
           final_bits + hash_bits + verify_bits;
  }
};

static double gamma_bits(long v) {  // Elias gamma of v + 1
  return 2.0 * std::floor(std::log2((double)v + 1.0)) + 1.0;
}

// End-of-protocol disjointness check (fp=end). The decoders ran without any avoidance, so a
// common element c may sit in both decoded sets (Bob "hallucinated" it, Alice absorbed it, or the
// reverse): the residual is zero but both sets are wrong. Such a pair is residual-neutral, so
// reverting it on both sides is free. Stage 1: the party S with the smaller decoded set sends a
// bitmap of h1(x) mod s for x in D_S (rANS Bernoulli coded). Stage 2: the other party R replies
// with the number of its decoded elements whose slot is occupied and, for each, the index of the
// slot among the occupied ones + an L-bit second hash. Stage 3 (only if there were hits): S sends
// one ack bit per hit. True common hallucinations always hit (same key), false hits cost L bits.
struct EndCheck {
  double stage1 = 0, stage2 = 0, stage3 = 0;
  long hits = 0, matches = 0;
  int extra_msgs = 0;
};
static EndCheck end_check(const Params &P, const Instance &I, Party &F, Party &O, uint64_t seed) {
  EndCheck E;
  auto decoded = [](Party &p) {
    std::vector<int32_t> v;
    for (long x = 0; x < (long)p.val.size(); ++x)
      if (p.val[x]) v.push_back((int32_t)x);
    return v;
  };
  std::vector<int32_t> dF = decoded(F), dO = decoded(O);
  bool s_is_f = dF.size() <= dO.size();
  Party &Sp = s_is_f ? F : O;
  Party &Rp = s_is_f ? O : F;
  std::vector<int32_t> &dS = s_is_f ? dF : dO, &dR = s_is_f ? dO : dF;
  double mS = std::max<size_t>(1, dS.size()), mR = (double)dR.size();
  const int L = P.long_hash;
  double idx_bits = std::ceil(std::log2(mS + 1));
  // choose s (both parties know mS, mR from the count headers)
  double best = INFINITY, s_best = 2 * mS;
  for (double x = 0.5; x <= 16.0; x += 0.05) {
    double s = std::ceil(mS * std::pow(2.0, x));
    double c = s * bin_entropy(mS / s) + mR * mS / s * (idx_bits + L);
    if (c < best) { best = c; s_best = s; }
  }
  uint64_t s = (uint64_t)s_best;
  uint64_t seed1 = mix(seed ^ 0xC0FFEE11ULL), seed2 = mix(seed ^ 0xBADC0DE5ULL);
  auto slot = [&](Party &p, int32_t x) {
    return (uint64_t)(((__uint128_t)mix(I.key[p.elems[x]] ^ seed1) * s) >> 64);
  };
  auto lh = [&](Party &p, int32_t x) {
    uint64_t h = mix(I.key[p.elems[x]] ^ seed2);
    return L >= 64 ? h : (h & ((1ULL << L) - 1));
  };
  std::unordered_map<uint64_t, std::vector<int32_t>> occ;
  for (int32_t x : dS) occ[slot(Sp, x)].push_back(x);
  std::vector<int32_t> bitmap(s, 0);
  for (auto &kv : occ) bitmap[kv.first] = 1;
  {
    double ones = (double)occ.size();
    if (ones >= 1) {
      std::map<int, double> pmf{{0, 1.0 - ones / s}, {1, ones / s}};
      E.stage1 = rans_bits(pmf, bitmap, 1) + 32;
    } else E.stage1 = 1;
  }
  std::vector<std::pair<int32_t, int32_t>> pairs;  // (S local, R local)
  for (int32_t y : dR) {
    auto it = occ.find(slot(Rp, y));
    if (it == occ.end()) continue;
    ++E.hits;
    uint64_t hy = lh(Rp, y);
    for (int32_t x : it->second)
      if (lh(Sp, x) == hy) { pairs.push_back({x, y}); break; }
  }
  E.stage2 = gamma_bits(E.hits) + E.hits * (idx_bits + L);
  E.stage3 = (double)E.hits;
  for (auto [x, y] : pairs) {
    ++E.matches;
    if (Sp.val[x]) Sp.peel(x, -Sp.val[x]);
    if (Rp.val[y]) Rp.peel(y, -Rp.val[y]);
    Sp.blocked_forever[x] = 1;
    Rp.blocked_forever[y] = 1;
    Sp.on_revert(x);
    Rp.on_revert(y);
  }
  // messages after F's final one: [O's stage 1], R's stage 2, [S's acks]
  E.extra_msgs = (s_is_f ? 0 : 1) + 1 + (E.hits > 0 ? 1 : 0);
  return E;
}

static double finger_bits(const std::vector<int32_t> &delta, uint32_t finger_s) {
  double ones = 0;
  for (int32_t b : delta) ones += b;
  if (ones < 1 || finger_s <= 1) return 0;
  double load = ones / finger_s;
  std::map<int, double> pmf{{0, 1.0 - load}, {1, load}};
  return rans_bits(pmf, delta, 1) + 32;
}

// ----------------------------------------------------------------------------- later: receiver model
// The receiver R of a residual message holds the previous residual, its own commitments x_R and the
// per-edge beliefs q2c of its last BP. Its model of the NEW view is
//   w_R,j = sum_{v in row j} X_v - N_j   (mod q),   N_j ~ Poi(mu_j),
// X_v ~ Bern(later_pc) for committed v (true, or a false commit the sender mirrored), Bern(q2c[edge])
// otherwise (0 for reverted pairs). The new residual is r_j = s_R (w_R,j - (M x_R)_j), so this gives a
// per-row pmf of r_j mod q that only R's private knowledge + public data determine (a Slepian-Wolf
// prior). pmf[j*q + c] = P(r_j = c mod q).
static void recv_model_pmf(const Params &P, const BPParty &R, double mu_total, int q,
                           std::vector<double> &pmf) {
  // joint per-row DP over (S_old, S_new - S_old): S_old = own uniques on row j in R's last view,
  // S_new adds the sender's new mirrors of R's false commits. Conditioned on the row's old residue
  // w_old_j (noise Poi(noise_j) of R's last decode), then new noise Poi(mu_j) is subtracted.
  const long l = R.I->l;
  
  const int CM = 24, DM = 4;
  pmf.assign((size_t)l * q, 0.0);
  std::vector<int32_t> own(l, 0);
  for (long v = 0; v < (long)R.val.size(); ++v)
    if (R.val[v]) for (int t = 0; t < R.deg(v); ++t) own[R.row_of(v, t)]++;
  std::vector<double> d((CM + 1) * (DM + 1)), wres(q), wold(q);
  const bool have_old = (long)R.w.size() == l && P.later_diag != 2;
  for (long j = 0; j < l; ++j) {
    std::fill(d.begin(), d.end(), 0.0);
    d[0] = 1;
    int top = 0, dtop = 0;
    for (int64_t p = R.row_start[j]; p < R.row_start[j + 1]; ++p) {
      int64_t e = R.row_edges[p];
      long v = (long)R.eown[e];
      double a, b;  // P(old 1, new 1), P(old 0, new 1)
      if (R.val[v]) {
        if (R.certified[v]) { a = 1; b = 0; }
        else { a = P.later_pc; b = (1 - P.later_pc) * P.later_pm; }
      } else if (R.blocked_forever[v]) { a = 0; b = 0; }
      else {
        double qq = std::min(1.0 - 1e-7, std::max(1e-7, (double)R.q2c[e]));
        if (P.later_temp != 1.0) {
          double L = std::log(qq / (1 - qq)) * P.later_temp + P.later_shift;
          qq = 1.0 / (1.0 + std::exp(-L));
        }
        a = std::min(1.0 - 1e-7, std::max(1e-7, qq)); b = 0;
      }
      double c = 1 - a - b;
      if (a <= 0 && b <= 0) continue;
      int nt = std::min(CM, top + 1), nd = std::min(DM, dtop + (b > 0 ? 1 : 0));
      for (int s = nt; s >= 0; --s)
        for (int dd = nd; dd >= 0; --dd) {
          double x = d[s * (DM + 1) + dd] * c;
          if (s) x += d[(s - 1) * (DM + 1) + dd] * a;
          if (dd && b > 0) x += d[s * (DM + 1) + dd - 1] * b;
          d[s * (DM + 1) + dd] = x;
        }
      top = nt; dtop = nd;
    }
    // weight by the old residue
    if (have_old) {
      double mo = std::max(1e-6, R.noise[j]);
      int wo = ((R.w[j] % q) + q) % q;
      int nmax = (int)std::ceil(mo + 8 * std::sqrt(mo) + 6);
      std::fill(wold.begin(), wold.end(), 0.0);
      for (int n = 0; n <= nmax; ++n) wold[n % q] += std::exp(-mo + n * std::log(mo) - std::lgamma(n + 1.0));
      // P(w_old = wo | s_old = s) = wold[(s - wo) mod q]
      for (int s = 0; s <= top; ++s) {
        double f = wold[(((s - wo) % q) + q) % q];
        for (int dd = 0; dd <= dtop; ++dd) d[s * (DM + 1) + dd] *= f;
      }
    }
    double mu = std::max(1e-6, R.mass[j] * mu_total);
    std::fill(wres.begin(), wres.end(), 0.0);
    int nmax = (int)std::ceil(mu + 8 * std::sqrt(mu) + 6);
    for (int n = 0; n <= nmax; ++n) {
      double pn = std::exp(-mu + n * std::log(mu) - std::lgamma(n + 1.0));
      for (int s = 0; s <= top; ++s)
        for (int dd = 0; dd <= dtop; ++dd) wres[(((s + dd - n) % q) + q) % q] += d[s * (DM + 1) + dd] * pn;
    }
    double sm = 0;
    for (int c = 0; c < q; ++c) sm += wres[c];
    for (int c = 0; c < q; ++c) {
      int rr = R.sign > 0 ? c - own[j] : own[j] - c;
      pmf[(size_t)j * q + (((rr % q) + q) % q)] = std::max(1e-12, wres[c] / sm);
    }
  }
}

static Result run_protocol(const Params &P, const Instance &I, long block_rows) {
  Result R;
  Shared S;
  S.r = I.y;
  long W = window_of(P);
  long bulk = P.matrix == "uniform" ? P.l : P.l - W + 1;
  double mu_b = (double)P.dB * P.kavg / bulk, mu_a = (double)P.dA * P.kavg / bulk;
  // honest: what the parties believe about dA, dB. delta = dB - dA = |B| - |A| is exact (sizes are
  // exchanged); d = dA + dB is estimated. Alice's dhat1 sets her SW rates; the decoders use dA_dec, dB_dec.
  const bool hest = P.honest && P.est;
  const double hdelta = (double)(P.dB - P.dA);
  double dA_dec = (double)P.dA, dB_dec = (double)P.dB;
  if (hest) {
    double dA1 = std::max(0.5, (P.d1 - hdelta) / 2), dB1 = std::max(0.5, (P.d1 + hdelta) / 2);
    // Alice's SW syndrome rates: her model load uses sw_dscale * dhat1 (an upper-side estimate, so that
    // an underestimate of d costs fewer NACK round trips)
    double ds = P.d1 * P.sw_dscale;
    mu_b = std::max(0.5, (ds + hdelta) / 2) * P.kavg / bulk; mu_a = std::max(0.5, (ds - hdelta) / 2) * P.kavg / bulk;
    dA_dec = dA1; dB_dec = dB1;
    R.h_first_hdr = 32 + 24;  // |A| and l (or dhat1) in Alice's first message header
  }
  if (P.honest && P.d_err != 0) { dA_dec = P.dA * (1 + P.d_err); dB_dec = P.dB * (1 + P.d_err); }
  const int Q = P.modq;
  const bool new_acct = !(P.fp == "smf" && Q == 0);
  // the 17-bit |D_sender| header sizes the end check and feeds noise=count|max; fp=sa needs neither
  const bool hdr_needed = !(P.fp == "sa" && P.noise != "count" && P.noise != "max");
  const bool count_hdr = P.hdr >= 0 ? P.hdr != 0 : (new_acct && hdr_needed);
  const bool count_final = P.final_msg >= 0 ? P.final_msg != 0 : new_acct;
  const double hdr_bits = std::ceil(std::log2((double)I.N + 1));
  // mod q: M1_A mod q is uniform from Bob's point of view (|A| k / l >> q), arithmetic-coded at
  // log2 q bits per counter, + 32 bits of header; no BCH layer (the decoder resolves aliasing)
  R.first_bits = Q > 0 ? P.l * std::log2((double)Q) + 32
                       : P.l * first_message_bits_per_counter(mu_b, mu_a);
  if (P.sethash) R.hash_bits += 64;  // h(A) rides on the first message
  int pre_msgs = 0;
  if (P.first == "sw") {
    std::vector<int32_t> M1A(P.l, 0), M1B(P.l, 0);
    for (long e = 0; e < I.N; ++e)
      for (int64_t t = I.off[e]; t < I.off[e + 1]; ++t) {
        int32_t row = I.cols[(size_t)t];
        if (I.type[e] != B_ONLY) M1A[row]++;
        if (I.type[e] != A_ONLY) M1B[row]++;
      }
    SWStats sw = sw_first_message(P, M1A, M1B, mu_b, mu_a, mix(P.seed ^ 0x5A5A5A5AULL ^ (uint64_t)I.key[0]), I);
    for (int q = 0; q < 3; ++q) { R.fm_Hmodel[q] = sw.Hmodel[q]; R.fm_Hx[q] = sw.Hx[q]; R.fm_Hself[q] = sw.Hself[q]; R.fm_m0[q] = (double)sw.m0[q]; }
    R.first_bits = sw.bits;
    pre_msgs = sw.extra_msgs;
    R.sw_increments = sw.increments;
    for (int p = 0; p < 3; ++p) { R.sw_plane_bits[p] = sw.plane_bits[p]; R.sw_inc_plane[p] = sw.inc_plane[p]; }
    R.sw_list_tests = sw.list_tests; R.sw_list_rescues = sw.list_rescues;
    R.d_p0 = sw.d_p0;
    if (!sw.ok) {
      R.success = false; R.sw_fail = true;
      if (P.honest) { R.rounds = pre_msgs + 1; R.h_abort_bits = 1; }  // Bob's give-up message
      return R;
    }
    if (P.sw_only) { R.success = true; R.rounds = pre_msgs; return R; }
    if (hest) {
      // Bob now holds y mod 8 and re-estimates d (MLE, delta known); he announces dhat2 in r1 (20 bits)
      double d2 = mle_d_mod(I.y, P.modq, P.kavg, P.l, hdelta, std::max(1.0, std::fabs(hdelta)), (double)I.N * 2);
      R.d2 = d2;
      if (P.dref) {
        dA_dec = std::max(0.5, (d2 - hdelta) / 2); dB_dec = std::max(0.5, (d2 + hdelta) / 2);
        R.h_r1_hdr = 20;
      }
      if (P.abort_ratio > 0 && (double)P.l / d2 < P.abort_ratio) {
        // early abort: the sketch is too small for the decoders; Bob says so (1 bit + dhat2)
        R.aborted = true; R.success = false;
        R.h_abort_bits = 1 + 20;
        R.rounds = pre_msgs + 1;
        return R;
      }
    }
  }
  R.dA_dec = dA_dec; R.dB_dec = dB_dec;

  double fail = P.failure_rate / std::max(1L, P.dB);
  auto [fs, fl] = signature_length((double)P.dA, (double)P.dB, fail);
  if (P.fp == "end" || P.fp == "sa") { fs = 1; fl = 0; }  // no SMF: no avoidance, no resolving hashes
  uint64_t fseed = mix(P.seed ^ 0xF1F1), rseed = mix(P.seed ^ 0x2E2E);

  MPParty mpA, mpB;
  BPParty bpA0, bpB0;
  BTParty btA, btB;
  BPParty &bpA = P.bt ? (BPParty &)btA : bpA0, &bpB = P.bt ? (BPParty &)btB : bpB0;
  Party *alis, *bela;
  if (P.decoder == "mp") {
    mpA.init(I, S, -1, P.dA, fs, fl, fseed, rseed);
    mpB.init(I, S, +1, P.dB, fs, fl, fseed, rseed);
    long max_peels = (long)(2.5 * (P.dA + P.dB));
    mpA.setup(max_peels);
    mpB.setup(max_peels);
    if (P.dA == 0) mpA.lb = 0;
    if (P.dB == 0) mpB.ub = 0;
    alis = &mpA; bela = &mpB;
  } else {
    // honest: the decoders' d_own priors are the parties' beliefs (round3: the true dA, dB)
    bpA.init(I, S, -1, P.honest ? std::lround(dA_dec) : P.dA, fs, fl, fseed, rseed);
    bpB.init(I, S, +1, P.honest ? std::lround(dB_dec) : P.dB, fs, fl, fseed, rseed);
    bpA.setup(P, block_rows);
    bpB.setup(P, block_rows);
    bpA.other = &bpB; bpB.other = &bpA;
    bpA.K_ = bpB.K_ = P.kavg;
    alis = &bpA; bela = &bpB;
  }
  // what the parties can observe: residual == 0 (mod q)
  auto residual_zero = [&]() {
    for (int32_t v : S.r)
      if (Q > 0 ? (v % Q) != 0 : v != 0) return false;
    return true;
  };
  auto decoded_count = [](Party &p) {
    long c = 0;
    for (auto v : p.val) c += v != 0;
    return c;
  };

  // ---- fp=sa: jointdec's incremental S_A containment check, ported to the (mod-q) costlayer stack.
  // Bob holds y (exactly with first=cs; only mod 8 with first=sw), his commitments x_B and the shared
  // residual r = y - M x_B + M x_A (mod q), so he holds S_A = r - y + M x_B = M x_A (mod q): the
  // per-row count of Alice's commitments. A hallucination pair (common c committed by both) has
  // S_A >= 1 on all k rows of c. Mod 8 a row with S_A = 8 would look empty; Alice therefore appends
  // to each of her messages the list of rows where her own count is >= q (sa_ovf=1; almost always
  // empty = 1 bit), which makes Bob's S_A exact. Each Bob turn: after decoding he sends a b-bit hash
  // of every committed, covered, not yet queried element (Elias-gamma count always sent). Each Alice
  // turn: before decoding she answers 1 bit per query (is it in A?); yes = common, both revert it
  // (Alice applies Bob's revert too, so the residual never shows half a pair) and block it forever;
  // no = Bob certifies it as B \ A and clamps it.
  const bool sa = P.fp == "sa";
  const uint64_t vseed = mix(P.seed ^ 0x7E57);
  std::vector<uint8_t> queried(sa ? bela->val.size() : 0, 0);
  std::vector<long> q_alice;
  struct Ans { long v; int ans; };
  std::vector<Ans> ans_bob;
  std::vector<int32_t> ovf_mult(sa && Q > 0 ? I.l : 0, 0);  // Bob's copy of Alice's overflow list
  std::vector<int32_t> a_local, b_local;                    // global -> local (diagnostics + Alice's lookup)
  {
    a_local.assign(I.N, -1); b_local.assign(I.N, -1);
    for (long v = 0; v < (long)alis->elems.size(); ++v) a_local[alis->elems[v]] = (int32_t)v;
    for (long v = 0; v < (long)bela->elems.size(); ++v) b_local[bela->elems[v]] = (int32_t)v;
  }
  const double vfail = P.sa_strict ? P.failure_rate / std::max(1L, P.honest ? std::lround(dB_dec) : P.dB) : P.failure_rate;
  int pool_L = (int)std::ceil(std::log2((double)(P.n_common + P.dA) + 1));  // later_pool: announced pool bit length
  auto pool_size = [&]() { return P.later_pool ? std::ldexp(1.0, pool_L) : (double)(P.n_common + P.dA); };
  auto hash_len = [&](long ns) {
    if (P.sa_hash > 0) return P.sa_hash;
    return std::min(64, (int)std::ceil(std::log2(std::max(1L, ns) * pool_size() / vfail)));
  };
  auto pq_len = [&]() { return std::min(64, std::max(1, (int)std::ceil(std::log2(pool_size() * P.later_pqf)))); };
  // later_pool: Alice's covered elements (all k rows covered by her own commitments)
  auto alice_cov = [&](std::vector<uint8_t> &cov) {
    std::vector<int32_t> cnt(I.l, 0);
    for (long a = 0; a < (long)alis->val.size(); ++a)
      if (alis->val[a]) for (int t = 0; t < alis->deg(a); ++t) cnt[alis->row_of(a, t)]++;
    cov.assign(alis->val.size(), 0);
    long n = 0;
    for (long a = 0; a < (long)alis->val.size(); ++a) {
      bool c = true;
      for (int t = 0; t < alis->deg(a) && c; ++t) c = cnt[alis->row_of(a, t)] >= 1;
      cov[a] = c; n += c;
    }
    return n;
  };
  std::vector<long> q_pre;   // later_pq >= 2: short-hash pre-queries (uncommitted deferred candidates)
  std::vector<long> pre_no;  // pre-queries Alice answered "no" (Bob certifies + commits them)
  long pool_sum = 0, pool_cnt = 0, pre_no_total = 0;
  // later_2s state
  int batch_b = 0;                                         // full hash length of Bob's last batch
  struct Maybe { long v; std::vector<long> as; int b2; };
  std::vector<Maybe> maybes;                               // Alice's "maybe" answers, for Bob to check
  std::vector<std::pair<long, long>> confirmed;            // (Bob local, Alice local) pairs Bob confirmed
  long maybe_total = 0, confirm_msgs = 0;
  const uint64_t s1seed = mix(vseed ^ 0x2525ULL), s2seed = mix(vseed ^ 0x3636ULL);
  auto hb = [&](long g, uint64_t sd, int b) { uint64_t h = mix(I.key[g] ^ sd); return b >= 64 ? h : (h & ((1ULL << b) - 1)); };
  // Alice applies the pairs Bob confirmed: she reverts her element and (implied) Bob's
  auto alice_apply_confirms = [&]() {
    for (auto [v, a] : confirmed) {
      alis->blocked_forever[a] = 1;
      if (alis->val[a]) { alis->peel(a, -alis->val[a]); ++R.pairs_found; }
      if (bela->val[v]) bela->peel(v, -bela->val[v]);
    }
    confirmed.clear();
  };
  auto vhash = [&](long global, int b) {
    uint64_t h = mix(I.key[global] ^ vseed);
    return b >= 64 ? h : (h & ((1ULL << b) - 1));
  };
  double msg_ver = 0;  // verification bits on the message being built (trace)
  auto add_ver = [&](double b) { R.verify_bits += b; msg_ver += b; };
  // Alice: rows where her commitment count reaches q (she knows it exactly); Bob stores the list
  auto alice_ovf = [&]() {
    if (sa && P.later_pool) {
      std::vector<uint8_t> cov;
      long n = alice_cov(cov);
      pool_L = std::max(1, (int)std::ceil(std::log2((double)n + 1)));
      pool_sum += n; pool_cnt++;
      add_ver(5);  // ceil(log2 |A_cov|) in 5 bits
    }
    if (!sa || Q <= 0 || !P.sa_ovf) return;
    std::vector<int32_t> cnt(I.l, 0);
    for (long a = 0; a < (long)alis->val.size(); ++a)
      if (alis->val[a])
        for (int t = 0; t < alis->deg(a); ++t) cnt[alis->row_of(a, t)]++;
    long nr = 0;
    double bits = 0;
    const double idx = std::ceil(std::log2((double)I.l));
    for (long j = 0; j < I.l; ++j) {
      ovf_mult[j] = cnt[j] / Q;
      if (ovf_mult[j] > 0) { ++nr; bits += idx + gamma_bits(ovf_mult[j] - 1); }
    }
    bits += gamma_bits(nr);
    R.ovf_rows += nr;
    R.ovf_bits += bits;
    add_ver(bits);
  };
  long pq_total = 0, pq_true = 0;
  std::vector<uint8_t> pq_mark(sa ? bela->val.size() : 0, 0);  // diagnostics: was pre-queried
  auto bob_send_suspects = [&](bool allow_pq = false) -> long {  // Bob: committed, covered by S_A, not yet queried
    std::vector<int32_t> SA(I.l), SAt(I.l);
    for (long j = 0; j < I.l; ++j) SAt[j] = S.r[j] - I.y[j];  // simulation keeps exact integers
    for (long v = 0; v < (long)bela->val.size(); ++v)
      if (bela->val[v])
        for (int t = 0; t < bela->deg(v); ++t) SAt[bela->row_of(v, t)] += 1;
    // what Bob can compute: S_A mod q (he holds r and y mod q only) + Alice's overflow list
    for (long j = 0; j < I.l; ++j) {
      if (Q > 0) SA[j] = ((SAt[j] % Q) + Q) % Q + Q * (P.sa_ovf ? ovf_mult[j] : 0);
      else SA[j] = SAt[j];
    }
    // diagnostics (ground truth, never used by a decoder): S_A really is Alice's commit count
    {
      std::vector<int32_t> cnt(I.l, 0);
      for (long a = 0; a < (long)alis->val.size(); ++a)
        if (alis->val[a])
          for (int t = 0; t < alis->deg(a); ++t) cnt[alis->row_of(a, t)]++;
      for (long j = 0; j < I.l; ++j) {
        if (cnt[j] != SAt[j]) R.sa_mismatch++;
        if (Q > 0 && P.sa_ovf && SA[j] != SAt[j]) R.sa_mismatch++;
        R.max_SA = std::max<long>(R.max_SA, SAt[j]);
      }
      R.sa_checks++;
    }
    q_alice.clear();
    for (long v = 0; v < (long)bela->val.size(); ++v) {
      if (!bela->val[v] || queried[v] || bela->certified[v]) continue;
      bool in = true, in_naive = true;
      for (int t = 0; t < bela->deg(v); ++t) {
        int32_t j = bela->row_of(v, t);
        in = in && SA[j] >= 1;
        in_naive = in_naive && (Q > 0 ? (((SAt[j] % Q) + Q) % Q) != 0 : SAt[j] >= 1);
      }
      int32_t a = a_local[bela->elems[v]];
      bool true_pair = a >= 0 && alis->val[a] != 0;
      if (true_pair && !in) R.missed++;
      if (true_pair && !in_naive) R.missed_naive++;
      if (in) { q_alice.push_back(v); queried[v] = 1; }
    }
    if (allow_pq && P.later_pq && P.decoder == "bp") {
      // later_pq: predicted coverage after this batch's suspects are reverted (most are pairs)
      BPParty &bb = bpB;
      std::vector<int32_t> SAp(SA);
      for (long v : q_alice)
        for (int t = 0; t < bela->deg(v); ++t) SAp[bela->row_of(v, t)]--;
      if ((long)bb.deferred_v.size() == (long)bela->val.size())
        for (long v = 0; v < (long)bela->val.size(); ++v) {
          bool cand = bb.deferred_v[v] || (!bb.floating.empty() && bb.floating[v] && bb.tot[v] > P.later_pq_llr);
          if (!cand || bela->val[v] || queried[v] || bela->blocked(v)) continue;
          bool in = true;
          for (int t = 0; t < bela->deg(v) && in; ++t) in = SAp[bela->row_of(v, t)] >= 1;
          if (!in && P.later_pq != 3) continue;
          if (P.later_pq == 1) { q_alice.push_back(v); queried[v] = 1; }
          else q_pre.push_back(v);
          pq_mark[v] = 1;
          ++pq_total; pq_true += I.type[bela->elems[v]] == B_ONLY;
        }
      if (P.later_pq >= 2) add_ver(gamma_bits((long)q_pre.size()) + (double)q_pre.size() * pq_len());
    }
    long ns = (long)q_alice.size();
    if (P.later_2s) {
      batch_b = ns ? hash_len(ns) : 0;
      add_ver(gamma_bits(ns) + (double)ns * (ns ? std::min(batch_b, pq_len()) : 0));  // count + short hashes
    } else
    add_ver(gamma_bits(ns) + (double)ns * (ns ? hash_len(ns) : 0));  // count + b-bit hashes
    R.suspects += ns;
    if (P.later_diag) {
      long np = 0, ncom = 0, nfl = 0, ndef = 0, npq = 0;
      BPParty &bb = bpB;
      for (long v : q_alice) {
        int32_t a = a_local[bela->elems[v]];
        np += a >= 0 && alis->val[a] != 0;
        ncom += a >= 0;
        if (!bb.floating.empty() && bb.floating[v]) ++nfl;
        npq += pq_mark[v];
        if (pq_mark[v]) fprintf(stderr, "    final suspect %ld was pre-queried (maybe); tot %.2f\n", v, bb.tot[v]);
        else fprintf(stderr, "    final suspect %ld not pre-queried; tot %.2f floating %d\n", v, bb.tot[v], (int)bb.floating[v]);
      }
      for (long v = 0; v < (long)bb.floating.size(); ++v) ndef += bb.floating[v] && bela->val[v] == 0 && I.type[bela->elems[v]] == B_ONLY;
      fprintf(stderr, "  LATERDIAG suspects: %ld (pairs %ld, common %ld, floated-last-decode %ld, pre-queried earlier %ld); floating true B-only left uncommitted %ld\n",
              ns, np, ncom, nfl, npq, ndef);
    }
    return ns;
  };
  auto alice_answer = [&]() {  // Alice: is each queried element in my set A? (1 bit each)
    alice_apply_confirms();
    long ns = (long)q_alice.size();
    std::vector<uint8_t> cov;
    if (P.later_pool && (ns || !q_pre.empty())) alice_cov(cov);  // her pool, before any revert below
    auto in_pool = [&](long a) { return !P.later_pool || cov[a]; };
    if (!q_pre.empty()) {
      // short-hash pre-queries: "no" only if no pool element matches (exact: a pre-queried candidate is
      // covered, so if it were in A it would be in the pool and match); 1 answer bit each
      const int bp = pq_len();
      const uint64_t pseed = mix(vseed ^ 0x9E9EULL);
      auto ph = [&](long g) { uint64_t h = mix(I.key[g] ^ pseed); return bp >= 64 ? h : (h & ((1ULL << bp) - 1)); };
      std::unordered_set<uint64_t> hs;
      for (long a = 0; a < (long)alis->val.size(); ++a) if (in_pool(a)) hs.insert(ph(alis->elems[a]));
      for (long v : q_pre) if (!hs.count(ph(bela->elems[v]))) pre_no.push_back(v);
      add_ver((double)q_pre.size());
      q_pre.clear();
    }
    if (!ns) return;
    if (P.later_2s) {
      const int b1 = std::min(batch_b, pq_len()), b2 = std::max(0, batch_b - b1);
      std::unordered_multimap<uint64_t, long> m1;
      for (long a = 0; a < (long)alis->val.size(); ++a) if (in_pool(a)) m1.insert({hb(alis->elems[a], s1seed, b1), a});
      for (long v : q_alice) {
        auto rg = m1.equal_range(hb(bela->elems[v], s1seed, b1));
        if (rg.first == rg.second) { ans_bob.push_back(Ans{v, 0}); add_ver(1); continue; }  // exact "no"
        Maybe M{v, {}, b2};
        for (auto it = rg.first; it != rg.second; ++it) M.as.push_back(it->second);
        // answer bit + multi flag (+ count) + b2 extension bits per matching element
        add_ver(2 + (M.as.size() > 1 ? gamma_bits((long)M.as.size() - 2) : 0) + (double)M.as.size() * b2);
        maybes.push_back(M);
        ++maybe_total;
      }
      q_alice.clear();
      return;
    }
    int b = hash_len(ns);
    add_ver((double)ns);
    std::unordered_multimap<uint64_t, long> amap;
    amap.reserve(alis->val.size() * 2);
    for (long a = 0; a < (long)alis->val.size(); ++a) if (in_pool(a)) amap.insert({vhash(alis->elems[a], b), a});
    for (long v : q_alice) {
      auto rg = amap.equal_range(vhash(bela->elems[v], b));
      Ans A{v, rg.first != rg.second};
      for (auto it = rg.first; it != rg.second; ++it) {
        long a = it->second;
        alis->blocked_forever[a] = 1;
        if (alis->val[a]) { alis->peel(a, -alis->val[a]); ++R.pairs_found; }
      }
      // Bob's revert is implied by the answer bit and Alice knows the column (the element is in A)
      if (A.ans && bela->val[v]) bela->peel(v, -bela->val[v]);
      ans_bob.push_back(A);
    }
    q_alice.clear();
  };
  auto bob_process = [&]() -> long {
    long nconf = (long)maybes.size();
    for (auto &M : maybes) {
      // Bob compares his element's extension with each of Alice's; equal = confirmed pair (the false
      // confirm probability is that of the full-length hash), otherwise v is not in A (certified)
      bool conf = false;
      for (long a : M.as)
        if (hb(alis->elems[a], s2seed, M.b2) == hb(bela->elems[M.v], s2seed, M.b2)) {
          confirmed.push_back({M.v, a}); conf = true; break;
        }
      if (conf) bela->blocked_forever[M.v] = 1;  // stays committed (clamped) until Alice's revert
      else { if (!bela->val[M.v]) bela->peel(M.v, bela->sign); bela->certified[M.v] = 1; }
      add_ver(1);  // confirm bit, on Bob's next message
    }
    maybes.clear();
    for (long v : pre_no) {  // certified B \ A by a pre-query: commit before decoding
      if (bela->blocked(v)) continue;
      if (!bela->val[v]) bela->peel(v, bela->sign);
      bela->certified[v] = 1;
      ++pre_no_total;
    }
    pre_no.clear();
    for (auto &A : ans_bob) {
      if (A.ans) bela->blocked_forever[A.v] = 1;  // already reverted inside the residual Alice sent
      else {
        if (!bela->val[A.v]) bela->peel(A.v, bela->sign);
        bela->certified[A.v] = 1;
      }
    }
    ans_bob.clear();
    return nconf;
  };
  auto count_pairs = [&]() {
    long c = 0;
    for (long v = 0; v < (long)bela->val.size(); ++v)
      if (bela->val[v]) {
        int32_t a = a_local.empty() ? -1 : a_local[bela->elems[v]];
        if (a >= 0 && alis->val[a]) ++c;
      }
    return c;
  };

  enum { AVOID, RESOLVE, FINISHED } status = AVOID;
  if (P.resolving_round < 0) { alis->enter_resolving(); bela->enter_resolving(); status = RESOLVE; }
  int comm_rounds = 0, actual = 0, round_in_resolve = 0;
  bool party_is_bob = false;
  std::vector<int32_t> last_sent, prev2;
  std::map<int, std::vector<int32_t>> Uhist;     // r1clip: part of the residual after message t that Alice does not hold
  std::map<int, std::vector<int32_t>> clip_elig; // r1clip: Alice's commit count per row when Bob clipped message t
  std::vector<uint8_t> prev_cover;  // combined_bt sa_float: Bob's S_A cover at his previous decode
  double final_rec_bits = 0;
  bool sa_zero_break = false;
 sa_restart:
  sa_zero_break = false;
  while (!residual_zero() && comm_rounds < P.max_rounds && status != FINISHED) {
    actual = std::max(actual, comm_rounds + 1);
    party_is_bob = !party_is_bob;
    Party &dec = party_is_bob ? *bela : *alis;
    Party &oth = party_is_bob ? *alis : *bela;
    prev2 = last_sent;  // the residual before it (sent by this party; both hold it)
    last_sent = S.r;    // the residual this party received
    msg_ver = 0;
    if (sa) { if (party_is_bob) bob_process(); else alice_answer(); }
    if (sa && party_is_bob && P.sa_float && P.decoder == "bp") {
      // combined_bt sa_float: Bob's candidates whose k rows all became covered by S_A (Alice's
      // commit counts, which Bob holds exactly: residues mod q + Alice's overflow list) since his
      // previous decode may be mirrors of an Alice hallucination ("ghost"). They float in this
      // decode: they may explain the +1s on their rows but are not newly committed. One decode
      // later the cover is no longer new and they are free (then the S_A check handles a mirror).
      std::vector<int32_t> SA(I.l);
      for (long j = 0; j < I.l; ++j) SA[j] = S.r[j] - I.y[j];  // = (r - y) mod q for Bob; exact here
      for (long v = 0; v < (long)bela->val.size(); ++v)
        if (bela->val[v])
          for (int t = 0; t < bela->deg(v); ++t) SA[bela->row_of(v, t)] += 1;
      if (Q > 0)
        for (long j = 0; j < I.l; ++j) SA[j] = ((SA[j] % Q) + Q) % Q + Q * (P.sa_ovf ? ovf_mult[j] : 0);
      BPParty &bb = bpB;
      bb.float_mask.assign(bela->val.size(), 0);
      if (prev_cover.empty()) prev_cover.assign(bela->val.size(), 0);
      for (long v = 0; v < (long)bela->val.size(); ++v) {
        bool cov = true;
        for (int t = 0; t < bela->deg(v) && cov; ++t) cov = SA[bela->row_of(v, t)] >= 1;
        bb.float_mask[v] = cov && !prev_cover[v];
        prev_cover[v] = cov;
      }
    }
    if (P.r1clip && !party_is_bob && P.decoder == "bp" && Uhist.count(comm_rounds - 1) &&
        !Uhist[comm_rounds - 1].empty() && clip_elig.count(comm_rounds - 1)) {
      // r1clip: on the rows Bob could clip (S_A = 0 when he sent), a received 0 means a residual
      // in {0, 1, 2, 3}, i.e. Alice's view residue (S_A - r) mod 8 is in {0, 7, 6, 5}; all other rows
      // are exact. r1clip=2 (first message only): a received -2 means a view residue in {2, 3, 4}.
      const auto &U = Uhist[comm_rounds - 1];
      const auto &el = clip_elig[comm_rounds - 1];
      bpA.amb.assign(I.l, 0);
      for (long j = 0; j < I.l; ++j) {
        if (el[j] != 0) continue;
        int c = center_mod(last_sent[j] - U[j], Q);
        if (c == 0) bpA.amb[j] = 0xE1;
        else if (P.r1clip == 2 && comm_rounds == 1 && c == -2) bpA.amb[j] = 0x1C;
      }
    }
    dec.decode();
    if (comm_rounds <= 1) {  // irregular diagnostics: first decode of each party (truth only labels)
      int side = party_is_bob ? 1 : 0;
      uint8_t mine = party_is_bob ? B_ONLY : A_ONLY;
      for (long v = 0; v < (long)dec.val.size(); ++v) {
        int d = std::min(15, dec.deg(v));
        bool tru = I.type[dec.elems[v]] == mine;
        if (tru) { R.dg_n[side][d]++; R.dg_tp[side][d] += dec.val[v] != 0; }
        else R.dg_fp[side][d] += dec.val[v] != 0;
      }
    }
    if (sa) { if (party_is_bob) bob_send_suspects(!residual_zero()); else alice_ovf(); }
    if (residual_zero() && dec.unresolved.empty()) {
      if (count_final) R.final_bits += 1 + (count_hdr ? hdr_bits : 0);  // "residual is zero" + |D|
      if (sa) {
        final_rec_bits += msg_ver + (count_final ? 1 + (count_hdr ? hdr_bits : 0) : 0);
        sa_zero_break = true;
      }
      if (P.fp == "end") {
        EndCheck E = end_check(P, I, dec, oth, mix(P.seed ^ (0x5151ULL + comm_rounds)));
        R.check_bits += E.stage1 + E.stage2 + E.stage3;
        R.check_hits += E.hits;
        R.reverted += E.matches;
        actual = std::max(actual, comm_rounds + 1 + E.extra_msgs);
        if (P.trace) {
          MsgRec m;
          m.round = comm_rounds + 1; m.sender = 9; m.resolve = E.stage1 + E.stage2 + E.stage3;
          m.n_new = E.matches;
          R.msgs.push_back(m);
        }
        if (!residual_zero()) { ++comm_rounds; continue; }  // a false long-hash match (~2^-L)
      }
      break;
    }
    // CommonSense codes the whole residual with one fitted Skellam. Alternatives, any of which a
    // sender may pick per message (2 bits to say which): block-adaptive coding of the residual,
    // or of its change since the residual the sender received (both sides hold that one; not
    // available for the first residual message, since Alice never saw y).
    MsgRec rec;
    rec.round = comm_rounds + 1;
    rec.sender = party_is_bob ? 1 : 0;
    // r1clip: the vectors the coder may use. Without r1clip they are S.r / last_sent / prev2.
    // With it, Bob's r1 is sent as min(r1, 0) on rows with r1 in {1, 2, 3} (pos1 = the clipped part,
    // which Bob keeps), Alice then sends r2 - pos1 = clip(r1) + S_A (what she holds) and Bob adds
    // pos1 back, and the next two messages use only contexts Alice holds (residual - pos1).
    // General form (r1clip=3): U_t = the part of the residual after message t that Alice does not
    // hold. Bob's clipped message t: U_t = pos (clipped part); Alice's message: U_t = U_{t-1} (she
    // sends what she holds, Bob adds U back); Bob's exact message: U_t = 0. The coded vector is
    // S.r - U_t, the contexts are last_sent - U_{t-1} and prev2 - U_{t-2}.
    std::vector<int32_t> clipR, clipLS, clipP2;
    const std::vector<int32_t> *pR = &S.r, *pLS = &last_sent, *pP2 = &prev2;
    double clip_hdr = 0;
    if (P.r1clip && Q == 8) {
      auto Uat = [&](int t) -> const std::vector<int32_t> * {
        auto it = Uhist.find(t);
        return (it == Uhist.end() || it->second.empty()) ? nullptr : &it->second;
      };
      std::vector<int32_t> Ut;
      if (party_is_bob && (comm_rounds == 0 || P.r1clip >= 3)) {
        // Bob clips rows where Alice holds no commitment (S_A = 0, which Bob knows exactly): there a
        // positive residue {1, 2, 3} is Bob's own undecoded mass only. In r1 (S_A = 0) every row.
        std::vector<int32_t> SAc(I.l, 0);
        for (long a = 0; a < (long)alis->val.size(); ++a)
          if (alis->val[a]) for (int t = 0; t < alis->deg(a); ++t) SAc[alis->row_of(a, t)]++;
        Ut.assign(I.l, 0);
        long sp = 0, nr = 0;
        for (long j = 0; j < I.l; ++j) {
          if (SAc[j] != 0) continue;
          int c = center_mod(S.r[j], Q);
          if (c >= 1 && c <= 3) { Ut[j] = c; sp += c; ++nr; }
          if (comm_rounds == 0 && P.r1clip == 2 && (c == -3 || c == 4)) { Ut[j] = c + 2; ++nr; }  // {-2,-3,-4} sent as -2
        }
        clip_hdr = P.r1clip == 2 ? 32 : 16;  // sum(s) of U: Alice's exact noise mass and her "residual is zero" test
        R.clip_rows += nr;
        R.clip_sum += sp;
        R.clip_msgs++;
        clip_elig[comm_rounds] = SAc;
      } else if (!party_is_bob) {
        if (auto u = Uat(comm_rounds - 1)) Ut = *u;
      }
      Uhist[comm_rounds] = Ut;
      auto sub = [&](const std::vector<int32_t> &v, const std::vector<int32_t> &u, std::vector<int32_t> &o) {
        o.resize(v.size());
        for (size_t j = 0; j < v.size(); ++j) o[j] = v[j] - u[j];
      };
      if (!Ut.empty()) { sub(S.r, Ut, clipR); pR = &clipR; }
      if (auto u = Uat(comm_rounds - 1)) { sub(last_sent, *u, clipLS); pLS = &clipLS; }
      if (auto u = Uat(comm_rounds - 2)) { sub(prev2, *u, clipP2); pP2 = &clipP2; }
    }
    const std::vector<int32_t> &CR = *pR, &LS = *pLS, &P2 = *pP2;
    {
      double g = residual_bits_global(CR, Q);
      double best = g;
      int coder = 0;
      for (long b : {block_rows, 4 * block_rows, 1024L}) {
        double c1 = residual_bits_blocks(CR, b, Q);
        if (c1 < best) { best = c1; coder = 1; }
        if (comm_rounds > 0) {
          std::vector<int32_t> diff(CR.size());
          for (size_t j = 0; j < diff.size(); ++j) diff[j] = CR[j] - LS[j];
          double c2 = residual_bits_blocks(diff, b, Q);
          if (c2 < best) { best = c2; coder = 2; }
        }
      }
      double sel = 2;
      if (P.ctx) {
        sel = 3;  // up to 6 coders
        double c0 = ctx_bits(CR, nullptr, nullptr, Q);
        if (c0 < best) { best = c0; coder = 3; }
        if (comm_rounds > 0) {
          double c1 = ctx_bits(CR, &LS, nullptr, Q);
          if (c1 < best) { best = c1; coder = 4; }
          if (comm_rounds > 1) {
            double c2 = ctx_bits(CR, &LS, &P2, Q);
            if (c2 < best) { best = c2; coder = 5; }
          }
        }
      }
      best += clip_hdr;
      R.residual_bits += g + clip_hdr;
      R.residual_block_bits += residual_bits_blocks(CR, block_rows, Q) + clip_hdr;
      R.residual_best_bits += best + sel;
      rec.res = best + sel; rec.res_global = g; rec.coder = coder; rec.ver = msg_ver;
      if (count_hdr) { R.hdr_bits += hdr_bits; rec.hdr = hdr_bits; }
      for (int32_t v : S.r) rec.nnz += Q > 0 ? (v % Q) != 0 : v != 0;
      rec.n_new = (long)dec.new_elements.size();
      rec.d_sender = decoded_count(dec);
    }
    if (P.r1sw && comm_rounds == 0 && party_is_bob && Q == 8 && P.decoder == "bp") {
      // r1sw: Bob's first residual as syndromes, decoded by Alice jointly with her set-BP. Ground
      // truth below only labels Alice's true -1 entries for the genie diagnostic.
      std::vector<uint8_t> apos(alis->elems.size(), 0);
      for (long v = 0; v < (long)alis->elems.size(); ++v) {
        int32_t g = alis->elems[v];
        apos[v] = I.type[g] == A_ONLY || (b_local[g] >= 0 && bela->val[b_local[g]] != 0);
      }
      R1Stats r1s = r1_sw_code(P, bpA, I, rec.res, apos, mix(P.seed ^ 0x1E1EULL ^ (uint64_t)I.key[1]));
      R.r1_raw = rec.res;
      R.residual_best_bits += r1s.bits - rec.res;
      rec.res = r1s.bits;
      pre_msgs += r1s.extra_msgs;
      R.r1s = r1s;
      if (P.verbose)
        fprintf(stderr, "  r1sw: raw %.0f sw %.0f bits, nacks %d, iters %ld, H %.3f/%.3f/%.3f, m0 %ld/%ld/%ld, "
                "mfin %ld/%ld/%ld, genie noise %.0f + set %.0f, fallback %d, dope %.0f\n",
                R.r1_raw, r1s.bits, r1s.nacks, r1s.iters, r1s.Hemp[0], r1s.Hemp[1], r1s.Hemp[2], r1s.m0[0],
                r1s.m0[1], r1s.m0[2], r1s.mfin[0], r1s.mfin[1], r1s.mfin[2], r1s.genie_noise_bits,
                r1s.genie_set_bits, (int)r1s.fallback, r1s.dope_bits);
      if (P.r1_only) {  // tuning aid: stop after r1 (success = r1 delivered; KB fields = first + r1 only)
        R.r1_bits = rec.res + rec.ver + rec.hdr;
        R.success = true;
        R.rounds = pre_msgs + 1;
        return R;
      }
    }
    if (P.later_diag && P.decoder == "bp" && Q > 0) {
      // diagnostics: cross-entropy of this residual under the receiver's private model (bits), with
      // the sender's leftover mass taken from the truth (oracle) and from the public-count formula
      BPParty &rb = party_is_bob ? bpA : bpB;
      uint8_t smine = party_is_bob ? B_ONLY : A_ONLY;
      long miss = 0, ghosts = 0;
      for (long v = 0; v < (long)dec.val.size(); ++v) {
        bool tru = I.type[dec.elems[v]] == smine;
        if (tru && !dec.val[v]) ++miss;
        if (!tru && dec.val[v]) ++ghosts;
      }
      std::vector<double> pm;
      double xo = 0, xp[3] = {0, 0, 0};
      recv_model_pmf(P, rb, (double)miss, Q, pm);
      for (long j = 0; j < I.l; ++j) {
        int a = ((S.r[j] % Q) + Q) % Q;
        xo -= std::log2(pm[(size_t)j * Q + a]);
        // planes: bit p given lower bits
        for (int p = 0; p < 3; ++p) {
          int m = 1 << p;
          double num = 0, den = 0;
          for (int c = 0; c < Q; ++c) {
            if ((c & (m - 1)) != (a & (m - 1))) continue;
            den += pm[(size_t)j * Q + c];
            if (((c >> p) & 1) == ((a >> p) & 1)) num += pm[(size_t)j * Q + c];
          }
          xp[p] -= std::log2(num / den);
        }
      }
      fprintf(stderr, "  LATERDIAG msg %d %s: coded %.0f  model xent %.0f (planes %.0f %.0f %.0f)  sender misses %ld ghosts %ld nnz %ld\n",
              comm_rounds + 1, party_is_bob ? "Bob->Alice" : "Alice->Bob", rec.res, xo, xp[0], xp[1], xp[2],
              miss, ghosts, rec.nnz);
    }
    auto delta = dec.update_fingerprints();
    double fb = finger_bits(delta, fs);
    R.finger_bits += fb;
    rec.fing = fb;
    // combined_bt: per-message totals of the first two residual messages (r1 = Bob's first)
    if (comm_rounds == 0) { R.r1_bits = rec.res + rec.ver + rec.hdr + fb; R.r1_res = rec.res + rec.hdr; }
    if (comm_rounds == 1) R.r2_bits = rec.res + rec.ver + rec.hdr + fb;
    oth.load_fingerprints(delta);
    if (!dec.unresolved.empty()) {
      double cost = dec.unresolved.size() * (double)(log2_ceil(fs) + fl);
      int extra = 1;
      size_t nu = dec.unresolved.size();
      int coll = oth.resolve_collision(dec);
      if (coll > 0) { cost += nu; extra = 2; }
      R.resolve_bits += cost;
      rec.resolve = cost;
      actual = std::max(actual, comm_rounds + extra + 1);
    }
    if (P.trace) R.msgs.push_back(rec);
    // combined_bt: a decode that deferred floating candidates it would have committed made
    // progress (the deferral ends next turn), so it does not count towards FINISHED. Without
    // floating, deferred == 0 and this is combined's rule unchanged.
    const bool progress = dec.has_new_elements() || dec.deferred > 0;
    if (!progress || comm_rounds == P.resolving_round) {
      if (status == AVOID) {
        status = RESOLVE;
        alis->enter_resolving();
        bela->enter_resolving();
      }
      if (!progress && round_in_resolve >= 2) status = FINISHED;
      ++round_in_resolve;
    }
    ++comm_rounds;
    if (P.verbose > 1) {
      long nz = 0;
      for (int32_t v : S.r) nz += v != 0;
      fprintf(stderr, "  round %d (%s): nonzero residual rows %ld, status %d\n", comm_rounds,
              party_is_bob ? "Bob" : "Alice", nz, (int)status);
      if (P.verbose > 2) {
        // fraction of each party's unique elements decoded, by decile of their first row
        for (Party *pp : {alis, bela}) {
          std::vector<long> got(10, 0), all(10, 0), fp(10, 0);
          uint8_t mine = pp->sign > 0 ? B_ONLY : A_ONLY;
          for (long v = 0; v < (long)pp->val.size(); ++v) {
            int32_t lo = (int32_t)P.l;
            for (int t = 0; t < pp->deg(v); ++t) lo = std::min(lo, pp->row_of(v, t));
            int b = (int)((long)lo * 10 / P.l);
            if (I.type[pp->elems[v]] == mine) { all[b]++; got[b] += pp->val[v] != 0; }
            else fp[b] += pp->val[v] != 0;
          }
          fprintf(stderr, "    %s decoded by decile:", pp->sign > 0 ? "Bob  " : "Alice");
          for (int b = 0; b < 10; ++b) fprintf(stderr, " %.2f", all[b] ? (double)got[b] / all[b] : 0.0);
          long f = 0;
          for (long x : fp) f += x;
          fprintf(stderr, "   false=%ld\n", f);
        }
      }
    }
  }
  // ---- fp=sa final verification (jointdec verify=2 end game). If Bob decoded last, his final
  // message already carried his suspects: Alice answers only if there were any (+1 message). If
  // Alice decoded last, her answers rode on her final message; Bob then sends one verification
  // message with the newly covered suspects (+1), and Alice answers if it is non-empty (+1).
  if (sa && sa_zero_break && residual_zero()) {
    R.pairs_at_end = count_pairs();
    int vm = 0;
    msg_ver = 0;
    if (party_is_bob) {
      alice_apply_confirms();  // confirms that rode on Bob's final message (applied locally)
      if (!q_alice.empty()) { alice_answer(); alice_ovf(); ++vm; }
      if (bob_process() > 0) { ++vm; ++confirm_msgs; alice_apply_confirms(); }  // Bob's confirm message
    } else if (P.later_end && alis->new_elements.empty() && pre_no.empty() && maybes.empty()) {
      // later_end: Alice's zeroing decode added no commitment, so S_A only shrank since Bob's last
      // check: no element of Bob's can be newly covered and his verification message would be empty.
      // Both sides know this (Alice's commits are hers; Bob sees no new coverage), so it is skipped.
      bob_process();
      R.end_skips++;
    } else {
      bob_process();
      ++vm;  // Bob's final verification message (carries his confirms, if any)
      if (bob_send_suspects() > 0) { alice_answer(); alice_ovf(); ++vm; }
      alice_apply_confirms();
      if (bob_process() > 0) { ++vm; ++confirm_msgs; alice_apply_confirms(); }
    }
    final_rec_bits += msg_ver;
    R.verify_msgs += vm;
    actual = std::max(actual, comm_rounds + 1 + vm);
    if (!residual_zero() && P.sa_cont && comm_rounds + 1 + vm < P.max_rounds) {
      // a verified revert / certification left a nonzero residual: keep decoding. Bob has received
      // everything (the last message was Alice's answers, or his own), so he decodes next.
      R.continued++;
      comm_rounds += 1 + vm;
      party_is_bob = false;
      if (status == FINISHED) status = RESOLVE;
      goto sa_restart;
    }
  }
  if (sa && P.trace) {
    MsgRec m;
    m.round = 1001; m.sender = 8; m.ver = final_rec_bits;
    R.msgs.push_back(m);
  }
  R.rounds = actual + pre_msgs;
  R.sw_msgs = pre_msgs;
  R.pq = pq_total; R.pq_true = pq_true; R.pre_no = pre_no_total;
  R.maybes = maybe_total; R.confirm_msgs = confirm_msgs;
  R.pool = pool_cnt ? (double)pool_sum / pool_cnt : 0;
  R.zero = residual_zero();
  R.pairs_left = count_pairs();
  bool ok = true;
  for (long v = 0; v < (long)alis->val.size() && ok; ++v)
    ok = (alis->val[v] != 0) == (I.type[alis->elems[v]] == A_ONLY);
  for (long v = 0; v < (long)bela->val.size() && ok; ++v)
    ok = (bela->val[v] != 0) == (I.type[bela->elems[v]] == B_ONLY);
  R.success = ok;
  if (P.sethash) {
    // Alice appends h(D_A); Bob checks h(B) - h(D_B) + h(D_A) == h(A). This holds iff
    // D_A - D_B == (A \ B) - (B \ A) as signed multisets, i.e. iff both sets are right up to
    // common hallucinations, which the end check has already removed (false pass: 2^-64).
    R.hash_bits += 64;
    R.hash_fail = R.zero && !ok;
  }
  {
    // honest silent-error accounting: the set hash cannot see a common pair (it cancels in
    // D_A - D_B), so a wrong end state counts as detected only if the signed multiset differs
    bool ms_ok = true;
    for (long e = 0; e < I.N && ms_ok; ++e) {
      int c = (a_local[e] >= 0 && alis->val[a_local[e]] != 0) - (b_local[e] >= 0 && bela->val[b_local[e]] != 0);
      int t = I.type[e] == A_ONLY ? 1 : I.type[e] == B_ONLY ? -1 : 0;
      ms_ok = c == t;
    }
    R.detected_by_hash = R.zero && !ok && P.sethash && !ms_ok;
    R.silent = R.zero && !ok && !R.detected_by_hash;
  }
  R.bp_iters = bpA.iters_total + bpB.iters_total;
  R.floated = bpA.floated_total + bpB.floated_total;
  if (P.bt) {
    R.bt_added = btA.added + btB.added; R.bt_removed = btA.removed + btB.removed;
    R.bt_filtered = btA.filtered + btB.filtered; R.bt_dfs = btA.dfs_fixed + btB.dfs_fixed;
  }
  return R;
}

// ----------------------------------------------------------------------------- honest driver
// One honest trial = (optional) Bob's pre-message, then attempts until one ends without a DETECTED
// failure (or max_attempts). Every attempt's bits and messages are charged.
// Messages: pre-message (est=1) + per attempt: Alice's first message + round3's count (SW NACK pairs +
// residual / verification messages) + the verdict ack (1 bit) when the residual reached zero, or Bob's
// abort / give-up message. Bits: pre (PSE + |B| + h(B)) + per attempt total_best() + headers + ack/abort.
struct HonestTrial {
  double bits = 0, msgs = 0, pre = 0, first = 0, r1 = 0, r2 = 0, rest = 0, ack = 0, hdr = 0, wasted = 0;
  double verify = 0, hash = 0;
  int attempts = 0, aborts = 0, swfails = 0, detected = 0;
  bool success = false, silent = false, gaveup = false;
  double d1 = 0, d2 = -1, dp0 = -1, l_first = 0, l_final = 0;
  int pse_levels = 0;
};
static Result honest_trial(const Params &P, uint64_t inst_seed, Instance &I, HonestTrial &H) {
  build_instance(P, inst_seed, I);  // the sets (keys, types); the matrix is rebuilt per attempt
  const double dtrue = (double)(P.dA + P.dB);
  double d1 = dtrue;
  if (P.est) {
    PSE E = pse_estimate(P, I, mix(P.seed ^ 0xE57E57ULL ^ inst_seed));
    d1 = E.dhat;
    H.pre = E.bits + 32;  // PSE + |B|
    H.pse_levels = E.levels;
    H.msgs += 1;          // Bob's pre-message
  }
  if (P.sethash) H.pre += 64;  // h(B) (with est=0 it rides on r1; same bits)
  H.bits += H.pre;
  H.d1 = d1;
  if (P.est_only) { H.success = true; H.attempts = 0; return Result(); }
  const double ratio = P.ratio_arg > 0 ? P.ratio_arg : (double)P.l / dtrue;
  long l = std::max(16L, (long)std::lround(ratio * d1 * P.est_margin));
  H.l_first = (double)l;
  double dknown = -1;  // Bob's dhat2 from an earlier attempt (announced in r1 / the abort message)
  Result first;
  for (int a = 0; a < P.max_attempts; ++a) {
    Params Q = P;
    Q.l = l;
    Q.d1 = dknown > 0 ? dknown : d1;  // a retry is sized and modelled with the better estimate
    if (a > 0) { Q.salt = mix(0xA77E0000ULL + (uint64_t)a); Q.seed = mix(P.seed ^ (0x7E7E0000ULL + (uint64_t)a)); }
    build_cols(Q, I);
    long W = window_of(Q);
    long block_rows = Q.block_rows > 0 ? Q.block_rows
                                       : (Q.matrix == "uniform" ? std::max(256L, Q.l / 64) : std::max(64L, W / 4));
    Result R = run_protocol(Q, I, block_rows);
    if (a == 0) first = R;
    ++H.attempts;
    double tb = R.total_best();
    double ab = R.h_abort_bits;
    double ack = 0, amsgs = 1 + R.rounds;  // + Alice's first message
    if (!R.aborted && !R.sw_fail && R.zero) { ack = 1; amsgs += 1; }  // verdict ack after the hash check
    else if (R.aborted || R.sw_fail) amsgs += 0;  // abort message is already in R.rounds
    double abits = tb + R.h_first_hdr + R.h_r1_hdr + ab + ack;
    H.bits += abits; H.msgs += amsgs;
    H.first += R.first_bits + R.h_first_hdr;
    H.r1 += R.r1_bits + R.h_r1_hdr;
    H.r2 += R.r2_bits;
    H.rest += tb - R.first_bits - R.r1_bits - R.r2_bits;
    H.ack += ab + ack;
    H.hdr += R.h_first_hdr + R.h_r1_hdr;
    H.verify += R.verify_bits; H.hash += R.hash_bits;
    if (a == 0) { H.d2 = R.d2; H.dp0 = R.d_p0; }
    if (R.d2 > 0) dknown = R.d2;
    H.l_final = (double)l;
    if (R.success || R.silent) { H.success = R.success; H.silent = R.silent; return first; }
    // detected failure (nonzero residual at max_rounds, set-hash mismatch, SW give-up, early abort): retry
    H.wasted += abits;
    H.aborts += R.aborted; H.swfails += R.sw_fail; H.detected += !R.aborted && !R.sw_fail;
    double rr = P.retry_ratio > 0 ? P.retry_ratio : ratio;
    long lg = (long)std::ceil(l * P.retry_grow);
    l = dknown > 0 ? std::max(lg, (long)std::lround(rr * dknown)) : lg;
  }
  H.gaveup = true;
  return first;
}

// ----------------------------------------------------------------------------- main
static double log2_binom(double n, double k) {
  return (std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1)) / std::log(2.0);
}

static Params parse_args(int argc, char **argv) {
  Params P;
  double ratio = -1;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto eq = a.find('=');
    if (eq == std::string::npos) { fprintf(stderr, "bad arg %s\n", a.c_str()); exit(1); }
    std::string key = a.substr(0, eq), v = a.substr(eq + 1);
    if (key == "n") P.n_common = std::stol(v);
    else if (key == "dA") P.dA = std::stol(v);
    else if (key == "dB") P.dB = std::stol(v);
    else if (key == "k") P.k = std::stoi(v);
    else if (key == "l") P.l = std::stol(v);
    else if (key == "ratio") ratio = std::stod(v);  // l = ratio * (dA + dB)
    else if (key == "matrix") P.matrix = v;
    else if (key == "W") P.W = std::stol(v);
    else if (key == "wfrac") P.wfrac = std::stod(v);
    else if (key == "offsets") P.offsets = v;
    else if (key == "decoder") P.decoder = P.dec_label = v;
    else if (key == "trials") P.trials = std::stoi(v);
    else if (key == "threads") P.threads = std::stoi(v);
    else if (key == "seed") P.seed = std::stoull(v);
    else if (key == "max_rounds") P.max_rounds = std::stoi(v);
    else if (key == "resolving_round") P.resolving_round = std::stoi(v);
    else if (key == "bp_iters") P.bp_iters = std::stoi(v);
    else if (key == "bp_damp") P.bp_damp = std::stod(v);
    else if (key == "bp_tol") P.bp_tol = std::stod(v);
    else if (key == "commit_llr") P.commit_llr = std::stod(v);
    else if (key == "block") P.block_rows = std::stol(v);
    else if (key == "verbose") P.verbose = std::stoi(v);
    else if (key == "fp") P.fp = v;
    else if (key == "modq") P.modq = std::stoi(v);
    else if (key == "sethash") P.sethash = std::stoi(v);
    else if (key == "hdr") P.hdr = std::stoi(v);
    else if (key == "long_hash") P.long_hash = std::stoi(v);
    else if (key == "final_msg") P.final_msg = std::stoi(v);
    else if (key == "trace") P.trace = std::stoi(v);
    else if (key == "resid_q") P.resid_q = std::stoi(v);
    else if (key == "noise") P.noise = v;
    else if (key == "ctx") P.ctx = std::stoi(v);
    else if (key == "first") P.first = v;
    else if (key == "sw_alpha") P.sw_alpha = std::stod(v);
    else if (key == "sw_beta") P.sw_beta = std::stod(v);
    else if (key == "sw_dv") P.sw_dv = std::stoi(v);
    else if (key == "sw_inc") P.sw_inc = std::stod(v);
    else if (key == "sw_iters") P.sw_iters = std::stoi(v);
    else if (key == "sw_f2") P.sw_f2 = std::stod(v);
    else if (key == "sw_alpha2") P.sw_alpha2 = std::stod(v);
    else if (key == "sw_clamp") P.sw_clamp = std::stod(v);
    else if (key == "sw_fh") P.sw_fh = std::stod(v);
    else if (key == "sw_dmax") P.sw_dmax = std::stoi(v);
    else if (key == "noise_floor") P.noise_floor = std::stod(v);
    else if (key == "sa_ovf") P.sa_ovf = std::stoi(v);
    else if (key == "sa_hash") P.sa_hash = std::stoi(v);
    else if (key == "sa_strict") P.sa_strict = std::stoi(v);
    else if (key == "sa_cont") P.sa_cont = std::stoi(v);
    else if (key == "commit_first") P.commit_first = std::stod(v);
    else if (key == "active_tol") P.active_tol = std::stod(v);
    else if (key == "sw_only") P.sw_only = std::stoi(v);
    else if (key == "sw_grow") P.sw_grow = std::stod(v);
    else if (key == "sw_list") P.sw_list = std::stoi(v);
    else if (key == "sw_list_thr") P.sw_list_thr = std::stod(v);
    else if (key == "sw_nodup") P.sw_nodup = std::stoi(v);
    else if (key == "failure_rate") P.failure_rate = std::stod(v);
    else if (key == "bt_ls") P.bt_ls = std::stoi(v);
    else if (key == "bt_margin") P.bt_margin = std::stod(v);
    else if (key == "bt_margin_first") P.bt_margin_first = std::stod(v);
    else if (key == "bt_mode") P.bt_mode = std::stoi(v);
    else if (key == "bt_dfs") P.bt_dfs = std::stoi(v);
    else if (key == "bt_dfs_nodes") P.bt_dfs_nodes = std::stoi(v);
    else if (key == "bp_float") P.bp_float = std::stoi(v);
    else if (key == "float_prior") P.float_prior = std::stod(v);
    else if (key == "sa_float") P.sa_float = std::stoi(v);
    else if (key == "bt_floor") P.bt_floor = std::stod(v);
    else if (key == "bt_warm") P.bt_warm = std::stoi(v);
    else if (key == "sw_bp") P.sw_bp = std::stoi(v);
    else if (key == "sw_bp_iters") P.sw_bp_iters = std::stoi(v);
    else if (key == "sw_bp_damp") P.sw_bp_damp = std::stod(v);
    else if (key == "sw_bp_mix") P.sw_bp_mix = std::stod(v);
    else if (key == "sw_dv2") P.sw_dv2 = std::stoi(v);
    else if (key == "sw_dmax2") P.sw_dmax2 = std::stoi(v);
    else if (key == "sw_f2b") P.sw_f2b = std::stod(v);
    else if (key == "sw_fhb") P.sw_fhb = std::stod(v);
    else if (key == "sw_q") P.sw_q = std::stoi(v);
    else if (key == "r1sw") P.r1sw = std::stoi(v);
    else if (key == "r1_a") { double x = std::stod(v); P.r1_a[0] = P.r1_a[1] = P.r1_a[2] = x; }
    else if (key == "r1_a0") P.r1_a[0] = std::stod(v);
    else if (key == "r1_a1") P.r1_a[1] = std::stod(v);
    else if (key == "r1_a2") P.r1_a[2] = std::stod(v);
    else if (key == "r1_inc") P.r1_inc = std::stod(v);
    else if (key == "r1_iters") P.r1_iters = std::stoi(v);
    else if (key == "r1_dv") P.r1_dv = std::stoi(v);
    else if (key == "r1_f2") P.r1_f2 = std::stod(v);
    else if (key == "r1_fh") P.r1_fh = std::stod(v);
    else if (key == "r1_dmax") P.r1_dmax = std::stoi(v);
    else if (key == "r1_nodup") P.r1_nodup = std::stoi(v);
    else if (key == "r1_tries") P.r1_tries = std::stoi(v);
    else if (key == "r1_list") P.r1_list = std::stoi(v);
    else if (key == "r1_list_thr") P.r1_list_thr = std::stod(v);
    else if (key == "r1_damp") P.r1_damp = std::stod(v);
    else if (key == "r1_inner") P.r1_inner = std::stoi(v);
    else if (key == "r1_hash") P.r1_hash = std::stoi(v);
    else if (key == "r1_warm") P.r1_warm = std::stoi(v);
    else if (key == "r1_stall") P.r1_stall = std::stoi(v);
    else if (key == "r1_only") P.r1_only = std::stoi(v);
    else if (key == "r1_dope") P.r1_dope = std::stod(v);
    else if (key == "r1clip") P.r1clip = std::stoi(v);
    else if (key == "later_diag") P.later_diag = std::stoi(v);
    else if (key == "later_pc") P.later_pc = std::stod(v);
    else if (key == "later_pm") P.later_pm = std::stod(v);
    else if (key == "later_temp") P.later_temp = std::stod(v);
    else if (key == "later_shift") P.later_shift = std::stod(v);
    else if (key == "later_pq") P.later_pq = std::stoi(v);
    else if (key == "later_pqf") P.later_pqf = std::stod(v);
    else if (key == "later_pq_llr") P.later_pq_llr = std::stod(v);
    else if (key == "later_pool") P.later_pool = std::stoi(v);
    else if (key == "later_end") P.later_end = std::stoi(v);
    else if (key == "later_2s") P.later_2s = std::stoi(v);
    else if (key == "kdist") P.kdist = v;
    else if (key == "kd_salt") P.kd_salt = std::stoull(v);
    else if (key == "rowsplit") {
      size_t col = v.find(':');
      if (col == std::string::npos) { fprintf(stderr, "rowsplit=f:a\n"); exit(1); }
      P.rs_f = std::stod(v.substr(0, col));
      P.rs_a = std::stoi(v.substr(col + 1));
    }
    else if (key == "honest") P.honest = std::stoi(v);
    else if (key == "est") P.est = std::stoi(v);
    else if (key == "est_m") P.est_m = std::stoi(v);
    else if (key == "est_levels") P.est_levels = std::stoi(v);
    else if (key == "est_margin") P.est_margin = std::stod(v);
    else if (key == "abort_ratio") P.abort_ratio = std::stod(v);
    else if (key == "retry_ratio") P.retry_ratio = std::stod(v);
    else if (key == "retry_grow") P.retry_grow = std::stod(v);
    else if (key == "max_attempts") P.max_attempts = std::stoi(v);
    else if (key == "dref") P.dref = std::stoi(v);
    else if (key == "sw_p0") P.sw_p0 = std::stoi(v);
    else if (key == "d_err") P.d_err = std::stod(v);
    else if (key == "est_only") P.est_only = std::stoi(v);
    else if (key == "sw_dscale") P.sw_dscale = std::stod(v);
    else { fprintf(stderr, "unknown key %s\n", key.c_str()); exit(1); }
  }
  if (ratio > 0) P.l = std::lround(ratio * (P.dA + P.dB));
  P.ratio_arg = ratio;
  if (P.honest && P.first != "sw") { fprintf(stderr, "honest needs first=sw\n"); exit(1); }
  if (P.honest && P.est && P.matrix != "uniform") { fprintf(stderr, "honest est=1 needs matrix=uniform\n"); exit(1); }
  // round4: rowsplit's per-block SW priors use the true dA, dB; not merged with the honest estimator
  if (P.honest && P.rs_a > 0) { fprintf(stderr, "honest does not support rowsplit\n"); exit(1); }
  P.kavg = P.k; P.kmax = P.kmin = P.k;
  if (P.rs_a > 0 && (!P.kdist.empty() || P.matrix != "uniform" || P.rs_a >= P.k || P.rs_f <= 0 || P.rs_f >= 1 ||
                     P.decoder == "mp" || P.r1sw)) {
    fprintf(stderr, "rowsplit needs regular k, matrix=uniform, 0 < a < k, 0 < f < 1, no mp / r1sw\n"); exit(1);
  }
  if (!P.kdist.empty()) {
    // "d1:w1,d2:w2,..."
    std::vector<double> w;
    size_t pos = 0;
    while (pos < P.kdist.size()) {
      size_t c = P.kdist.find(',', pos);
      std::string it = P.kdist.substr(pos, c == std::string::npos ? std::string::npos : c - pos);
      size_t col = it.find(':');
      if (col == std::string::npos) { fprintf(stderr, "bad kdist item %s\n", it.c_str()); exit(1); }
      int d = std::stoi(it.substr(0, col));
      double ww = std::stod(it.substr(col + 1));
      if (d < 1 || d > 15 || ww < 0) { fprintf(stderr, "bad kdist item %s\n", it.c_str()); exit(1); }
      if (ww > 0) { P.kd_deg.push_back(d); w.push_back(ww); }
      if (c == std::string::npos) break;
      pos = c + 1;
    }
    double sw = 0, sd = 0;
    for (size_t i = 0; i < w.size(); ++i) { sw += w[i]; sd += w[i] * P.kd_deg[i]; }
    if (sw <= 0) { fprintf(stderr, "empty kdist\n"); exit(1); }
    double c = 0;
    for (size_t i = 0; i < w.size(); ++i) { c += w[i] / sw; P.kd_cdf.push_back(c); }
    P.kd_cdf.back() = 1.0;
    P.kavg = sd / sw;
    P.kmax = *std::max_element(P.kd_deg.begin(), P.kd_deg.end());
    P.kmin = *std::min_element(P.kd_deg.begin(), P.kd_deg.end());
    if (P.decoder == "mp" || P.r1sw) { fprintf(stderr, "kdist supports decoder=bp|jd|bt without r1sw\n"); exit(1); }
    if (P.matrix != "uniform") { fprintf(stderr, "kdist needs matrix=uniform\n"); exit(1); }
  }
  if (P.decoder == "bt") {
    // combined_bt: bt = jointdec's BP (exact noise mass, active set) + backtrack's search
    P.bt = 1;
    P.decoder = "jd";
  }
  if (P.decoder == "jd") {
    // jointdec's decoder: BP with the exact noise mass and the active-set schedule
    P.decoder = "bp";
    if (P.noise == "moment") P.noise = "exact";
    if (P.active_tol <= 0) P.active_tol = 1e-4;
  }
  if (P.sw_q != 4 && P.sw_q != 8) { fprintf(stderr, "sw_q must be 4 or 8\n"); exit(1); }
  if (P.first == "sw" && P.modq == 0) P.modq = P.sw_q;  // Bob learns y mod sw_q (default 8)
  if (P.first == "sw" && P.modq != P.sw_q) { fprintf(stderr, "first=sw implies modq=sw_q\n"); exit(1); }
  if (P.modq > 0 && P.decoder != "bp") { fprintf(stderr, "modq needs decoder=bp\n"); exit(1); }
  if (P.fp != "smf" && P.fp != "end" && P.fp != "sa") { fprintf(stderr, "fp must be smf, end or sa\n"); exit(1); }
  if (P.sw_only && P.first != "sw") { fprintf(stderr, "sw_only needs first=sw\n"); exit(1); }
  if (P.r1clip && P.r1sw) { fprintf(stderr, "r1clip and r1sw are exclusive\n"); exit(1); }
  if (P.r1clip && (P.first != "sw" || P.decoder != "bp")) { fprintf(stderr, "r1clip needs first=sw and decoder=bp|jd|bt\n"); exit(1); }
  if (P.matrix == "uniform") P.offsets = "-";
  return P;
}

int main(int argc, char **argv) {
  Params P = parse_args(argc, argv);
  long W = window_of(P);
  long block_rows = P.block_rows > 0 ? P.block_rows
                                     : (P.matrix == "uniform" ? std::max(256L, P.l / 64) : std::max(64L, W / 4));
  std::atomic<int> next{0};
  std::mutex mu;
  int n_ok = 0, n_zero = 0, n_silent = 0, n_hashfail = 0, n_swfail = 0, n_hashdet = 0;
  double s_susp = 0, s_pf = 0, s_pend = 0, s_pleft = 0, s_missed = 0, s_missed_naive = 0, s_ovfrows = 0, s_mism = 0;
  double s_cont = 0, s_vmsgs = 0, s_ver = 0, s_ovfb = 0, s_incp[3] = {0, 0, 0}, s_planeb[3] = {0, 0, 0};
  long maxSA = 0;
  double s_ltests = 0, s_lresc = 0;
  double s_swinc = 0, s_first_all = 0;
  double s_check = 0, s_hdr = 0, s_final = 0, s_hash = 0, s_reverted = 0, s_hits = 0;
  std::map<int, std::array<double, 16>> per_msg;
  double s_total = 0, s_total_blk = 0, s_rounds = 0, s_secs = 0, s_iters = 0;
  double s_first = 0, s_res = 0, s_resb = 0, s_resbest = 0, s_fing = 0, s_resolve = 0, s_total_best = 0;
  double fm_H[3] = {0, 0, 0}, fm_X[3] = {0, 0, 0}, fm_S[3] = {0, 0, 0}, fm_M[3] = {0, 0, 0}, fm_pb[3] = {0, 0, 0};
  double y_preno = 0, y_skip = 0, y_pool = 0, y_maybe = 0, y_cmsg = 0;
  double y_r1res = 0, y_laterres = 0, y_swmsg = 0, y_pq = 0, y_pqt = 0, y_vmsg = 0;
  double x_r1 = 0, x_r2 = 0, x_add = 0, x_rem = 0, x_filt = 0, x_dfs = 0, x_float = 0, x_missed_pairs = 0;
  // r1sw accumulators (KB-type fields over successful trials, counts over all trials)
  double y_sw = 0, y_raw = 0, y_nacks = 0, y_iters = 0, y_fb = 0, y_genie_n = 0, y_genie_s = 0, y_lres = 0, y_dope = 0, y_crows = 0, y_csum = 0;
  double y_m0[3] = {0, 0, 0}, y_mf[3] = {0, 0, 0}, y_H[3] = {0, 0, 0}, y_pb[3] = {0, 0, 0};
  double z_n[2][16] = {{0}}, z_tp[2][16] = {{0}}, z_fp[2][16] = {{0}}, z_deg = 0;
  std::vector<HonestTrial> hs;
  auto worker = [&]() {
    Instance I;
    while (true) {
      int t = next.fetch_add(1);
      if (t >= P.trials) break;
      uint64_t s = P.seed * 1000003ULL + (uint64_t)t * 7919ULL + 17;
      auto t0 = std::chrono::steady_clock::now();
      HonestTrial H;
      Result R;
      if (P.honest) R = honest_trial(P, splitmix64(s), I, H);  // R = the first attempt (old fields)
      else {
        build_instance(P, splitmix64(s), I);
        t0 = std::chrono::steady_clock::now();
        R = run_protocol(P, I, block_rows);
      }
      R.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      std::lock_guard<std::mutex> g(mu);
      if (P.honest) {
        hs.push_back(H);
        if (P.verbose)
          fprintf(stderr, "honest trial %d: ok=%d silent=%d attempts=%d aborts=%d bits=%.0f msgs=%.0f d1=%.1f dp0=%.1f d2=%.1f l=%.0f..%.0f\n",
                  t, (int)H.success, (int)H.silent, H.attempts, H.aborts, H.bits, H.msgs, H.d1, H.dp0, H.d2, H.l_first, H.l_final);
      }
      n_ok += R.success;
      for (int sd = 0; sd < 2; ++sd) for (int d = 0; d < 16; ++d) { z_n[sd][d] += R.dg_n[sd][d]; z_tp[sd][d] += R.dg_tp[sd][d]; z_fp[sd][d] += R.dg_fp[sd][d]; }
      z_deg += (double)I.off[I.N] / I.N;
      n_zero += R.zero;
      n_silent += R.silent;
      n_hashdet += R.detected_by_hash;
      s_susp += R.suspects; s_pf += R.pairs_found; s_pend += R.pairs_at_end; s_pleft += R.pairs_left;
      s_missed += R.missed; s_missed_naive += R.missed_naive; s_ovfrows += R.ovf_rows; s_mism += R.sa_mismatch;
      maxSA = std::max(maxSA, R.max_SA); s_cont += R.continued; s_vmsgs += R.verify_msgs;
      for (int p = 0; p < 3; ++p) s_incp[p] += R.sw_inc_plane[p];
      s_ltests += R.sw_list_tests; s_lresc += R.sw_list_rescues;
      n_hashfail += R.hash_fail;
      n_swfail += R.sw_fail;
      s_swinc += R.sw_increments;
      s_first_all += R.first_bits;
      x_add += R.bt_added; x_rem += R.bt_removed; x_filt += R.bt_filtered; x_dfs += R.bt_dfs;
      x_float += R.floated; x_missed_pairs += R.missed;
      for (int q = 0; q < 3; ++q) { fm_H[q] += R.fm_Hmodel[q]; fm_X[q] += R.fm_Hx[q]; fm_S[q] += R.fm_Hself[q]; fm_M[q] += R.fm_m0[q]; fm_pb[q] += R.sw_plane_bits[q]; }
      if (R.success) { x_r1 += R.r1_bits; x_r2 += R.r2_bits; }
      y_pq += R.pq; y_pqt += R.pq_true; y_preno += R.pre_no; y_skip += R.end_skips; y_pool += R.pool;
      y_maybe += R.maybes; y_cmsg += R.confirm_msgs;
      if (R.success) {
        y_r1res += R.r1_res; y_swmsg += R.sw_msgs; y_vmsg += R.verify_msgs;
        y_laterres += R.residual_best_bits + R.final_bits + R.hdr_bits - R.r1_res;
      }
      if (R.success) {
        y_sw += R.r1s.bits; y_raw += R.r1_raw; y_genie_n += R.r1s.genie_noise_bits; y_genie_s += R.r1s.genie_set_bits; y_dope += R.r1s.dope_bits;
        for (int p = 0; p < 3; ++p) { y_m0[p] += R.r1s.m0[p]; y_mf[p] += R.r1s.mfin[p]; y_H[p] += R.r1s.Hemp[p]; y_pb[p] += R.r1s.plane_bits[p]; }
      }
      y_crows += R.clip_rows; y_csum += R.clip_sum;
      y_nacks += R.r1s.nacks; y_iters += R.r1s.iters; y_fb += R.r1s.fallback; y_lres += R.r1s.list_rescues;
      if (R.success) {
        double extra = R.check_bits + R.hdr_bits + R.final_bits + R.hash_bits + R.verify_bits;
        s_ver += R.verify_bits; s_ovfb += R.ovf_bits;
        for (int p = 0; p < 3; ++p) s_planeb[p] += R.sw_plane_bits[p];
        double tot = R.first_bits + R.residual_bits + R.finger_bits + R.resolve_bits + extra;
        double totb = R.first_bits + R.residual_block_bits + R.finger_bits + R.resolve_bits + extra;
        double totbest = R.total_best();
        s_check += R.check_bits; s_hdr += R.hdr_bits; s_final += R.final_bits; s_hash += R.hash_bits;
        s_reverted += R.reverted; s_hits += R.check_hits;
        for (auto &m : (P.trace == 2 ? std::vector<MsgRec>() : R.msgs)) {
          auto &a = per_msg[m.sender == 9 ? 1000 : m.round];
          a[0] += m.res; a[1] += m.res_global; a[2] += m.fing; a[3] += m.resolve; a[4] += m.hdr;
          a[5] += m.nnz; a[6] += m.n_new; a[7] += m.d_sender; a[8] += 1; a[9 + m.coder] += 1; a[15] += m.ver;
        }
        s_total += tot; s_total_blk += totb; s_total_best += totbest; s_resbest += R.residual_best_bits;
        s_first += R.first_bits; s_res += R.residual_bits; s_resb += R.residual_block_bits;
        s_fing += R.finger_bits; s_resolve += R.resolve_bits; s_rounds += R.rounds;
      }
      if (P.trace == 2)  // trace=2: per-message table over ALL trials (incl. failures)
        for (auto &m : R.msgs) {
          auto &a = per_msg[m.sender == 9 ? 1000 : m.round];
          a[0] += m.res; a[1] += m.res_global; a[2] += m.fing; a[3] += m.resolve; a[4] += m.hdr;
          a[5] += m.nnz; a[6] += m.n_new; a[7] += m.d_sender; a[8] += 1; a[9 + m.coder] += 1; a[15] += m.ver;
        }
      s_secs += R.secs;
      s_iters += R.bp_iters;
      if (P.verbose)
        fprintf(stderr, "trial %d ok=%d zero=%d rounds=%d first=%.0f res=%.0f resblk=%.0f fing=%.0f resolve=%.0f %.1fs\n",
                t, R.success, R.zero, R.rounds, R.first_bits, R.residual_bits, R.residual_block_bits,
                R.finger_bits, R.resolve_bits, R.secs);
    }
  };
  std::vector<std::thread> th;
  for (int i = 0; i < std::max(1, std::min(P.threads, P.trials)); ++i) th.emplace_back(worker);
  for (auto &t : th) t.join();

  double lb = log2_binom((double)(P.n_common + P.dA), (double)P.dA) +
              log2_binom((double)(P.n_common + P.dB), (double)P.dB);
  // ideal first message: per-row entropy of the Skellam difference
  std::vector<double> mass = row_edge_mass(P);
  double first_ideal = 0;
  std::map<long, std::pair<double, long>> cls;
  for (double m : mass) { auto &c = cls[std::llround(m * 1e7)]; c.first = m; c.second++; }
  for (auto &kv : cls) first_ideal += kv.second.second * H_skellam(kv.second.first * P.dB, kv.second.first * P.dA);
  double ok = std::max(1, n_ok);
  printf("{\"n_common\":%ld,\"dA\":%ld,\"dB\":%ld,\"k\":%d,\"l\":%ld,\"ratio\":%.4f,\"matrix\":\"%s\",\"W\":%ld,"
         "\"wfrac\":%.4f,\"offsets\":\"%s\",\"decoder\":\"%s\",\"trials\":%d,\"success\":%d,\"zero_residual\":%d,"
         "\"silent_errors\":%d,\"avg_rounds\":%.2f,\"avg_total_bits\":%.0f,\"avg_total_KB\":%.2f,"
         "\"avg_total_blocks_KB\":%.2f,\"avg_first_KB\":%.2f,\"avg_residual_KB\":%.2f,"
         "\"avg_residual_blocks_KB\":%.2f,\"avg_finger_KB\":%.2f,\"avg_resolve_KB\":%.2f,"
         "\"avg_total_best_KB\":%.2f,\"avg_residual_best_KB\":%.2f,\"first_ideal_KB\":%.2f,\"lower_bound_KB\":%.2f,\"total_over_lb\":%.3f,\"total_blocks_over_lb\":%.3f,\"total_best_over_lb\":%.3f,"
         "\"block_rows\":%ld,\"avg_bp_iters\":%.0f,\"avg_secs\":%.2f",
         P.n_common, P.dA, P.dB, P.k, P.l, (double)P.l / (P.dA + P.dB), P.matrix.c_str(),
         P.matrix == "uniform" ? 0L : W, P.matrix == "uniform" ? 0.0 : (double)W / P.l, P.offsets.c_str(),
         P.decoder.c_str(), P.trials, n_ok, n_zero, n_silent, s_rounds / ok, s_total / ok, s_total / ok / 8000,
         s_total_blk / ok / 8000, s_first / ok / 8000, s_res / ok / 8000, s_resb / ok / 8000, s_fing / ok / 8000,
         s_resolve / ok / 8000, s_total_best / ok / 8000, s_resbest / ok / 8000, first_ideal / 8000, lb / 8000, (s_total / ok) / lb, (s_total_blk / ok) / lb, (s_total_best / ok) / lb,
         block_rows, s_iters / std::max(1, P.trials), s_secs / std::max(1, P.trials));
  // costlayer fields
  printf(",\"fp\":\"%s\",\"modq\":%d,\"sethash\":%d,\"seed\":%llu,\"hash_fail\":%d,\"avg_check_KB\":%.3f,"
         "\"avg_hdr_KB\":%.3f,\"avg_final_KB\":%.4f,\"avg_hash_KB\":%.3f,\"avg_reverted\":%.2f,\"avg_check_hits\":%.2f",
         P.fp.c_str(), P.modq, P.sethash, (unsigned long long)P.seed, n_hashfail, s_check / ok / 8000,
         s_hdr / ok / 8000, s_final / ok / 8000, s_hash / ok / 8000, s_reverted / ok, s_hits / ok);
  printf(",\"first\":\"%s\",\"ctx\":%d,\"commit_llr\":%.2f,\"noise\":\"%s\",\"sw_alpha\":%.3f,\"sw_fail\":%d,"
         "\"avg_sw_increments\":%.2f,\"avg_first_all_KB\":%.3f",
         P.first.c_str(), P.ctx, P.commit_llr, P.noise.c_str(), P.sw_alpha, n_swfail,
         s_swinc / std::max(1, P.trials), s_first_all / std::max(1, P.trials) / 8000);
  // combined fields. Per-trial averages over ALL trials: suspects, pairs_*, missed*, ovf_rows,
  // increments; over successful trials: KB fields. missed = true pairs that Bob's rule failed to
  // flag (must be 0); missed_naive = what treating S_A == 0 mod q as empty would have missed.
  const double nt = std::max(1, P.trials);
  printf(",\"variant\":\"combined\",\"decoder_arg\":\"%s\",\"commit_first\":%.2f,\"active_tol\":%g,"
         "\"sw_alpha2\":%.3f,\"sw_inc\":%.3f,\"sw_grow\":%.2f,\"sa_ovf\":%d,\"sa_strict\":%d,"
         "\"avg_verify_KB\":%.3f,\"avg_ovf_KB\":%.4f,\"avg_suspects\":%.2f,\"avg_pairs_found\":%.2f,"
         "\"avg_pairs_at_end\":%.2f,\"pairs_left_total\":%.0f,\"missed_total\":%.0f,\"missed_naive_total\":%.0f,"
         "\"ovf_rows_total\":%.0f,\"max_SA\":%ld,\"sa_mismatch\":%.0f,\"avg_verify_msgs\":%.2f,\"continued\":%.0f,"
         "\"hash_detected\":%d,\"sw_inc_plane1\":%.3f,\"sw_inc_plane2\":%.3f,"
         "\"plane0_KB\":%.3f,\"plane1_KB\":%.3f,\"plane2_KB\":%.3f,\"sw_only\":%d,\"sw_list\":%d,\"sw_list_thr\":%.2f,\"avg_sw_list_tests\":%.1f,\"avg_sw_list_rescues\":%.3f,\"sw_nodup\":%d",
         P.dec_label.empty() ? P.decoder.c_str() : P.dec_label.c_str(), P.commit_first, P.active_tol,
         P.sw_alpha2, P.sw_inc, P.sw_grow, P.sa_ovf, P.sa_strict,
         s_ver / ok / 8000, s_ovfb / ok / 8000, s_susp / nt, s_pf / nt, s_pend / nt, s_pleft, s_missed,
         s_missed_naive, s_ovfrows, maxSA, s_mism, s_vmsgs / nt, s_cont, n_hashdet, s_incp[1] / nt,
         s_incp[2] / nt, s_planeb[0] / ok / 8000, s_planeb[1] / ok / 8000, s_planeb[2] / ok / 8000, P.sw_only, P.sw_list, P.sw_list_thr, s_ltests / nt, s_lresc / nt, P.sw_nodup);
  // combined_bt fields (appended; every field above is combined/sim.cpp's). r1 / r2 = Bob's first /
  // Alice's first residual message incl. its verification bits; rest = total - first - r1.
  // detected_failures = trials - success - silent; bt_* = per-trial sums over both parties.
  printf(",\"variant2\":\"combined_bt\",\"bt\":%d,\"bt_mode\":%d,\"bt_margin\":%.2f,\"bt_margin_first\":%.2f,"
         "\"bt_dfs\":%d,\"bt_floor\":%.2f,\"bt_warm\":%d,\"bp_float\":%d,\"sa_float\":%d,\"float_prior\":%.3f,\"avg_r1_KB\":%.3f,\"avg_r2_KB\":%.3f,"
         "\"avg_rest_KB\":%.3f,\"detected_failures\":%d,\"avg_bt_added\":%.1f,\"avg_bt_removed\":%.1f,"
         "\"avg_bt_filtered\":%.1f,\"avg_bt_dfs_fixed\":%.1f,\"avg_floated\":%.1f",
         P.bt, P.bt_mode, P.bt_margin, P.bt_margin_first, P.bt_dfs, P.bt_floor, P.bt_warm, P.bp_float, P.sa_float, P.float_prior,
         x_r1 / ok / 8000, x_r2 / ok / 8000, (s_total_best - s_first - x_r1) / ok / 8000,
         P.trials - n_ok - n_silent, x_add / nt, x_rem / nt, x_filt / nt, x_dfs / nt, x_float / nt);
  (void)x_missed_pairs;
  // firstmsg: per-plane entropy diagnostics over all trials (bits per counter): Hmodel = Skellam plane
  // entropy, Hx = cross-entropy of Bob's priors against the true bits, Hself = Bob's own entropy
  // estimate, m0 = initial syndrome rows / l, sent = all plane bits incl. NACKs / l
  printf(",\"variant3\":\"firstmsg\",\"sw_q\":%d,\"sw_bp\":%d,\"sw_bp_iters\":%d,\"sw_bp_damp\":%.2f,\"sw_bp_mix\":%.2f,\"sw_dv2\":%d,\"sw_f2b\":%.2f,\"sw_fhb\":%.2f,\"sw_dmax2\":%d",
         P.sw_q, P.sw_bp, P.sw_bp_iters, P.sw_bp_damp, P.sw_bp_mix, P.sw_dv2, P.sw_f2b, P.sw_fhb, P.sw_dmax2);
  for (int q = 1; q < 3; ++q)
    printf(",\"p%d_Hmodel\":%.4f,\"p%d_Hx\":%.4f,\"p%d_Hself\":%.4f,\"p%d_m0\":%.4f,\"p%d_sent\":%.4f",
           q, fm_H[q] / nt, q, fm_X[q] / nt, q, fm_S[q] / nt, q, fm_M[q] / nt / P.l, q, fm_pb[q] / nt / P.l);
  printf(",\"variant3\":\"r1sw\",\"r1sw\":%d,\"r1_a0\":%.3f,\"r1_a1\":%.3f,\"r1_a2\":%.3f,\"r1_inc\":%.3f,\"r1_dv\":%d,"
         "\"r1_f2\":%.2f,\"r1_fh\":%.2f,\"r1_dmax\":%d,\"r1_list\":%d,\"r1_damp\":%.2f,\"r1_iters\":%d,\"r1_stall\":%d,\"r1_warm\":%d,"
         "\"avg_r1sw_KB\":%.3f,\"avg_r1raw_KB\":%.3f,\"avg_r1_nacks\":%.2f,\"r1_fallbacks\":%.0f,\"avg_r1_iters\":%.0f,"
         "\"avg_r1_list_rescues\":%.2f,\"avg_r1_genie_noise_KB\":%.3f,\"avg_r1_genie_set_KB\":%.3f,"
         "\"r1_H\":[%.4f,%.4f,%.4f],\"r1_m0\":[%.0f,%.0f,%.0f],\"r1_mfin\":[%.0f,%.0f,%.0f],\"r1_plane_KB\":[%.3f,%.3f,%.3f],\"r1_dope\":%.3f,\"avg_r1_dope_KB\":%.3f,\"r1clip\":%d,\"avg_clip_rows\":%.1f,\"avg_clip_sum\":%.1f",
         P.r1sw, P.r1_a[0], P.r1_a[1], P.r1_a[2], P.r1_inc, P.r1_dv, P.r1_f2, P.r1_fh, P.r1_dmax, P.r1_list, P.r1_damp,
         P.r1_iters, P.r1_stall, P.r1_warm, y_sw / ok / 8000, y_raw / ok / 8000, y_nacks / nt, y_fb, y_iters / nt, y_lres / nt,
         y_genie_n / ok / 8000, y_genie_s / ok / 8000, y_H[0] / ok, y_H[1] / ok, y_H[2] / ok, y_m0[0] / ok, y_m0[1] / ok,
         y_m0[2] / ok, y_mf[0] / ok, y_mf[1] / ok, y_mf[2] / ok, y_pb[0] / ok / 8000, y_pb[1] / ok / 8000, y_pb[2] / ok / 8000, P.r1_dope, y_dope / ok / 8000, P.r1clip, y_crows / nt, y_csum / nt);
  // later fields (appended). Per-message breakdown over successful trials: first | r1 = Bob's first
  // residual (coded residual only) | later_res = all other residuals + final message | verify = all
  // suspect hashes, counts, answers, overflow lists | hash = set hashes. They sum to avg_total_best_KB.
  // Rounds: sw_msgs = SW NACK/increment messages, verify_msgs = end-game verification messages.
  printf(",\"variant3\":\"later\",\"later_pq\":%d,\"avg_pq\":%.2f,\"avg_pq_true\":%.2f,"
         "\"b_first_KB\":%.3f,\"b_r1_KB\":%.3f,\"b_later_res_KB\":%.3f,\"b_verify_KB\":%.3f,\"b_hash_KB\":%.3f,"
         "\"avg_sw_msgs\":%.2f,\"avg_end_verify_msgs\":%.2f,\"later_pqf\":%.1f,\"later_pool\":%d,\"later_end\":%d,"
         "\"avg_pre_no\":%.2f,\"avg_end_skips\":%.2f,\"avg_pool\":%.0f,\"later_2s\":%d,\"avg_maybes\":%.2f,\"avg_confirm_msgs\":%.3f",
         P.later_pq, y_pq / nt, y_pqt / nt, s_first / ok / 8000, y_r1res / ok / 8000, y_laterres / ok / 8000,
         s_ver / ok / 8000, s_hash / ok / 8000, y_swmsg / ok, y_vmsg / ok, P.later_pqf, P.later_pool, P.later_end,
         y_preno / nt, y_skip / nt, y_pool / nt, P.later_2s, y_maybe / nt, y_cmsg / nt);
  // irregular fields (appended): degree mix, realised mean degree, per-degree first-decode statistics
  // over all trials (Bob = his first decode, Alice = her first decode): n = own uniques of that degree,
  // tp = committed, fp = false commits of that degree (per trial)
  printf(",\"variant4\":\"irregular\",\"kdist\":\"%s\",\"kavg\":%.4f,\"kdeg_real\":%.4f,\"load\":%.4f,\"rs_f\":%.3f,\"rs_a\":%d,\"first_dec\":{",
         P.kdist.c_str(), P.kavg, z_deg / nt, P.kavg * (P.dA + P.dB) / P.l, P.rs_f, P.rs_a);
  {
    bool f1 = true;
    for (int sd = 1; sd >= 0; --sd)
      for (int d = 0; d < 16; ++d) {
        if (z_n[sd][d] == 0 && z_fp[sd][d] == 0) continue;
        printf("%s\"%s%d\":[%.1f,%.1f,%.1f]", f1 ? "" : ",", sd ? "B" : "A", d, z_n[sd][d] / nt, z_tp[sd][d] / nt, z_fp[sd][d] / nt);
        f1 = false;
      }
  }
  printf("}");
  if (P.honest) {
    // honest fields: averages over ALL trials (failed attempts, retries and give-ups included); *_ok over
    // trials whose final state is correct. h_msgs counts every message (pre-message, each attempt's first
    // message, SW NACK pairs, residual / verification messages, verdict ack or abort).
    double nT = std::max<size_t>(1, hs.size());
    double sb = 0, sm = 0, sp = 0, sf = 0, s1 = 0, s2 = 0, sr = 0, sa = 0, sh = 0, sw = 0, sv = 0, shs = 0;
    double sbo = 0, smo = 0, e1 = 0, e2 = 0, ep = 0, eff = 0, att = 0;
    int nok = 0, nsil = 0, ngu = 0, nab = 0, nswf = 0, ndet = 0, nfirst = 0, nretr = 0, maxatt = 0;
    double dtrue = (double)(P.dA + P.dB);
    for (auto &H : hs) {
      sb += H.bits; sm += H.msgs; sp += H.pre; sf += H.first; s1 += H.r1; s2 += H.r2; sr += H.rest;
      sa += H.ack; sh += H.hdr; sw += H.wasted; sv += H.verify; shs += H.hash;
      nok += H.success; nsil += H.silent; ngu += H.gaveup; nab += H.aborts; nswf += H.swfails; ndet += H.detected;
      nfirst += H.attempts == 1 && H.success; nretr += H.attempts > 1; maxatt = std::max(maxatt, H.attempts);
      att += H.attempts;
      if (H.success) { sbo += H.bits; smo += H.msgs; }
      e1 += std::pow(H.d1 / dtrue - 1, 2);
      if (H.d2 > 0) e2 += std::pow(H.d2 / dtrue - 1, 2);
      if (H.dp0 > 0) ep += std::pow(H.dp0 / dtrue - 1, 2);
      eff += H.l_first / dtrue;
    }
    double ko = std::max(1, nok);
    printf(",\"variant5\":\"honest\",\"honest\":%d,\"est\":%d,\"est_m\":%d,\"est_levels\":%d,\"est_margin\":%.3f,"
           "\"abort_ratio\":%.3f,\"retry_ratio\":%.3f,\"retry_grow\":%.3f,\"max_attempts\":%d,\"dref\":%d,\"sw_p0\":%d,\"d_err\":%.4f,\"sw_dscale\":%.3f,"
           "\"h_trials\":%d,\"h_success\":%d,\"h_silent\":%d,\"h_gaveup\":%d,\"h_first_try_ok\":%d,\"h_retried\":%d,"
           "\"h_aborts\":%d,\"h_swfails\":%d,\"h_detected\":%d,\"h_avg_attempts\":%.3f,\"h_max_attempts\":%d,"
           "\"h_KB\":%.4f,\"h_msgs\":%.3f,\"h_KB_ok\":%.4f,\"h_msgs_ok\":%.3f,\"h_over_lb\":%.4f,"
           "\"h_pre_KB\":%.4f,\"h_first_KB\":%.4f,\"h_r1_KB\":%.4f,\"h_r2_KB\":%.4f,\"h_rest_KB\":%.4f,\"h_ack_KB\":%.5f,"
           "\"h_hdr_KB\":%.4f,\"h_wasted_KB\":%.4f,\"h_verify_KB\":%.4f,\"h_hash_KB\":%.4f,"
           "\"h_d1_rms\":%.4f,\"h_dp0_rms\":%.4f,\"h_d2_rms\":%.4f,\"h_eff_ratio\":%.4f,\"h_pse_levels\":%d",
           P.honest, P.est, P.est_m, P.est_levels, P.est_margin, P.abort_ratio, P.retry_ratio, P.retry_grow,
           P.max_attempts, P.dref, P.sw_p0, P.d_err, P.sw_dscale, (int)hs.size(), nok, nsil, ngu, nfirst, nretr, nab, nswf, ndet,
           att / nT, maxatt, sb / nT / 8000, sm / nT, sbo / ko / 8000, smo / ko, (sb / nT) / lb,
           sp / nT / 8000, sf / nT / 8000, s1 / nT / 8000, s2 / nT / 8000, sr / nT / 8000, sa / nT / 8000,
           sh / nT / 8000, sw / nT / 8000, sv / nT / 8000, shs / nT / 8000,
           std::sqrt(e1 / nT), std::sqrt(ep / nT), std::sqrt(e2 / nT), eff / nT, hs.empty() ? 0 : hs[0].pse_levels);
  }
  if (P.trace) {
    // per message, averaged over successful trials (n = how many successful trials had it);
    // r = 1000 is the end check. res = best residual coder incl. 2-bit selector.
    printf(",\"per_msg\":[");
    bool first = true;
    for (auto &kv : per_msg) {
      auto &a = kv.second;
      double c = std::max(1.0, a[8]);
      printf("%s{\"r\":%d,\"n\":%.0f,\"res\":%.0f,\"res_global\":%.0f,\"fing\":%.0f,\"resolve\":%.0f,\"hdr\":%.0f,"
             "\"nnz\":%.0f,\"new\":%.1f,\"d_sender\":%.1f,\"ver\":%.0f,\"coder\":[%.0f,%.0f,%.0f,%.0f,%.0f,%.0f]}",
             first ? "" : ",", kv.first, a[8], a[0] / c, a[1] / c, a[2] / c, a[3] / c, a[4] / c, a[5] / c,
             a[6] / c, a[7] / c, a[15] / c, a[9], a[10], a[11], a[12], a[13], a[14]);
      first = false;
    }
    printf("]");
  }
  printf("}\n");
  return 0;
}
