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
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <queue>
#include <set>
#include <string>
#include <thread>
#include <unordered_map>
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
  // ---- protocol=fresh (twoway/archive/protocol): fresh, re-sized sketches of the believed intersection
  std::string proto = "pingpong";  // pingpong (CommonSense, bidir_sim) | fresh
  double tau = 4.0;           // commit threshold (LLR) when the zero-residual test fails
  double rest_ratio = 8.0;    // later sketch rows per expected remaining element (noisy case)
  int rest_k = 5;
  std::string rest_matrix = "uniform";
  double rest_wfrac = 0.1;
  double ow_ratio = 8.0;      // later sketch rows per expected element when sender believes it is complete
  int ow_k = 5;
  std::string ow_matrix = "uniform";  // sc = coupled (tested: worse at these sizes)
  double ow_wfrac = 0.05;
  long sc_min_u = 150;        // below this many expected elements use a uniform matrix
  long min_rows = 24;
  int max_msgs = 12;
  int ow_iters = 1500;        // BP iterations for later (one-way-like) sketches
  int first_sender = 0;       // 0 = party with the smaller difference (ties: Alice), 1 = Alice, 2 = Bob
  int header_bits = 64;       // per sketch message: |I_s|, |X_s|, size estimate, flags
  int peel = 1;               // exact peeling before BP when the sender believes it is complete
  int joint = 0;              // reserved
  double rest_noise = 3.0;    // extra rows per expected noise element (sender's misses)
  int fp_mode = 1;            // 0: fingerprint deltas with every sketch (SMF style); 1: only the final
                              //    decoder fingerprints its commits at the end (one extra message)
  int uncommit = 1;           // decoders may also flip own earlier commits back (signed BP variables)
  double uncommit_cap = 12.0; // cap on the prior confidence of an existing commit
  double uncommit_max_bel = 10.0;  // only commits with belief below this are reconsidered
  double tau_exact = 6.0;     // commit threshold when a one-way (exact) decode fails to zero the residual
  int request = 1;            // receiver with misses asks a complete sender for another sketch
  int stall_fresh = 1;        // after a stalled decode, send a fresh (re-randomised) sketch, not a fold
  double f_pow = 1.5;         // later sizes scale with (log(n/u)/log(101))^f_pow (BP threshold grows with n/u)
  long add_rows = 32;         // extra rows on every later sketch (small remainders need a floor)
  double exact_noise = 1e-3;  // noise floor (per-row Poisson rate) in the decoder
  std::string msg_type = "fresh";  // later messages: fresh | fold (folded residual) | auto
  double fold_ratio = 8.0, fold_ow_ratio = 6.0, fold_noise = 3.0;
  double fold_max_noise = 0.15;  // msg_type=hybrid: fold a noisy step only if misses <= this * u
};

// ----------------------------------------------------------------------------- matrix
static long window_of(const Params &P) {
  if (P.matrix == "uniform") return P.l;
  long W = P.W > 0 ? P.W : (long)std::llround(P.wfrac * P.l);
  return std::max<long>(std::min<long>(W, P.l), 4L * P.k);
}

static void element_rows(const Params &P, long W, uint64_t key, int32_t *out) {
  Rng rng(key * 0x9E3779B97F4A7C15ULL ^ 0xD1B54A32D192ED03ULL);
  const int k = P.k;
  long base = 0, range = P.l;
  bool tle = false;
  if (P.matrix != "uniform") {
    base = (long)rng.below(P.l - W + 1);
    range = W;
    tle = P.offsets == "tle";
  }
  for (int t = 0; t < k; ++t) {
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
  if (P.matrix == "uniform") {
    for (auto &m : mass) m = (double)P.k / P.l;
    return mass;
  }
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
  int k;
  std::vector<uint64_t> key;
  std::vector<uint8_t> type;
  std::vector<int32_t> cols;  // N*k
  std::vector<int32_t> y;     // M1_B - M1_A
};

static void build_instance(const Params &P, uint64_t seed, Instance &I) {
  I.N = P.n_common + P.dA + P.dB;
  I.l = P.l;
  I.k = P.k;
  long W = window_of(P);
  Rng rng(seed);
  I.key.resize(I.N);
  for (auto &x : I.key) x = rng.next();
  I.type.assign(I.N, COMMON);
  for (long e = 0; e < P.dA; ++e) I.type[e] = A_ONLY;
  for (long e = P.dA; e < P.dA + P.dB; ++e) I.type[e] = B_ONLY;
  I.cols.resize((size_t)I.N * I.k);
  for (long e = 0; e < I.N; ++e) element_rows(P, W, I.key[e], &I.cols[(size_t)e * I.k]);
  I.y.assign(I.l, 0);
  for (long e = 0; e < I.N; ++e) {
    int s = I.type[e] == B_ONLY ? 1 : I.type[e] == A_ONLY ? -1 : 0;
    if (s)
      for (int t = 0; t < I.k; ++t) I.y[I.cols[(size_t)e * I.k + t]] += s;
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
static double residual_bits_global(const std::vector<int32_t> &r) {
  double m, s;
  mean_var(r, 0, r.size(), m, s);
  double mu1 = std::max(0.0, (m + s) / 2), mu2 = std::max(0.0, (s - m) / 2);
  return rans_bits(skellam_pmf(mu1, mu2), r, 2) + 64;
}

// Block-adaptive variant: one Skellam fit per block of rows (1-bit "all zero" flag per block,
// 16 bits of quantized parameters otherwise), one rANS stream.
static double residual_bits_blocks(const std::vector<int32_t> &r, long block) {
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
    bits += 16 + rans_bits(skellam_pmf(mu1, mu2), part, 2) - 33;  // 2 x 8-bit log-quantized rates; stream overhead counted once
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
  bool resolving = false;

  int k() const { return I->k; }
  int32_t row_of(long local, int t) const { return I->cols[(size_t)elems[local] * I->k + t]; }
  uint32_t finger(long local) const {
    return (uint32_t)(((__uint128_t)mix(I->key[elems[local]] ^ fseed) * finger_s) >> 64);
  }
  uint64_t resolve_hash(long local) const {
    uint64_t h = mix(I->key[elems[local]] ^ rseed);
    return finger_l >= 64 ? h : (h & ((1ULL << finger_l) - 1));
  }
  bool blocked(long local) const {
    return blocked_forever[local] || (!resolving && finger_s > 1 && other_fingers[finger(local)]);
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
    row_start.assign(inst.l + 1, 0);
    for (long v = 0; v < n; ++v)
      for (int t = 0; t < inst.k; ++t) row_start[row_of(v, t) + 1]++;
    for (long j = 0; j < inst.l; ++j) row_start[j + 1] += row_start[j];
    row_edges.resize(row_start.back());
    std::vector<int64_t> fill(row_start.begin(), row_start.end() - 1);
    for (long v = 0; v < n; ++v)
      for (int t = 0; t < inst.k; ++t) row_edges[fill[row_of(v, t)]++] = (int64_t)v * inst.k + t;
    val.assign(n, 0);
    other_fingers.assign(finger_s, 0);
    my_fingers.assign(finger_s, {});
    finger_sent.assign(finger_s, 0);
    is_new.assign(n, 0);
    blocked_forever.assign(n, 0);
    new_elements.clear();
    unresolved.clear();
    unresolved_ids.clear();
    resolving = false;
  }

  // DoroCode::peel(element, delta) on the shared code + result bookkeeping
  void peel(long local, int delta) {
    S->peels++;
    for (int t = 0; t < k(); ++t) S->r[row_of(local, t)] -= delta;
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
  std::vector<float> q2c, c2v;
  std::vector<double> tot;
  std::vector<double> noise;  // per row Poisson noise rate (other party's undecoded uniques)
  long block = 1024;
  bool started = false;
  long iters_total = 0;

  void setup(const Params &prm, long block_rows) {
    P = &prm;
    block = block_rows;
    size_t ne = elems.size() * (size_t)k();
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
        for (int t = 0; t < k(); ++t) w[row_of(v, t)] += val[v];
    if (sign < 0)
      for (auto &x : w) x = -x;
  }

  long decode() override {
    std::vector<int32_t> w;
    view(w);
    // per-block Skellam moment fit: E[w] = muS - muN, Var[w] = muS + muN
    for (size_t lo = 0; lo < w.size(); lo += block) {
      size_t hi = std::min(w.size(), lo + (size_t)block);
      double m, s;
      mean_var(w, lo, hi, m, s);
      double muN = std::max(1e-4, (s - m) / 2);
      for (size_t j = lo; j < hi; ++j) noise[j] = muN;
    }
    const long n = (long)elems.size();
    const int K = k();
    double pi = std::min(0.5, std::max(1e-9, (double)d_own / n));
    const double prior = std::log(pi / (1 - pi)), CL = 30.0;
    // blocked elements (other party's fingerprints during avoidance, reverted collisions) keep
    // their current state, as in DoroDecoder where they are never pushed to the queue
    std::vector<uint8_t> frozen(n, 0);
    for (long v = 0; v < n; ++v) frozen[v] = blocked(v) ? (val[v] ? 2 : 1) : 0;
    for (long v = 0; v < n; ++v)
      if (frozen[v])
        for (int t = 0; t < K; ++t) q2c[(size_t)v * K + t] = frozen[v] == 2 ? 1.f : 0.f;
    std::vector<double> pre, suf, pois;
    std::vector<uint8_t> hard(n, 0);
    int stable = 0, it = 0;
    for (; it < P->bp_iters; ++it) {
      for (long j = 0; j < I->l; ++j) {
        int64_t s0 = row_start[j], s1 = row_start[j + 1];
        long deg = (long)(s1 - s0);
        if (deg == 0) continue;
        int wj = w[j];
        double mu = noise[j];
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
        double s = prior;
        for (int t = 0; t < K; ++t) s += c2v[(size_t)v * K + t];
        max_change = std::max(max_change, std::fabs(std::max(-CL, std::min(CL, s)) - std::max(-CL, std::min(CL, tot[v]))));
        tot[v] = s;
        hard[v] = frozen[v] ? frozen[v] == 2 : s > 0;
        if (frozen[v]) continue;
        for (int t = 0; t < K; ++t) {
          double p = 1.0 / (1.0 + std::exp(-(s - c2v[(size_t)v * K + t])));
          float &q = q2c[(size_t)v * K + t];
          q = (float)(P->bp_damp * q + (1 - P->bp_damp) * p);
        }
      }
      // converged messages, not merely stable hard decisions: with coupling, confidence grows as
      // a wave over many iterations while the hard decisions can stay flat
      if (it > 0 && max_change < P->bp_tol) ++stable; else stable = 0;
      if (it + 1 >= P->bp_min_iters && stable >= P->bp_stable) { ++it; break; }
    }
    iters_total += it;
    // commit the new decision set
    clear_new();
    long changes = 0;
    for (long v = 0; v < n; ++v) {
      // hysteresis: a new commitment needs confidence, an existing one only a positive LLR
      bool keep = frozen[v] ? frozen[v] == 2 : (val[v] ? tot[v] > 0 : tot[v] > P->commit_llr);
      int want = keep ? sign : 0;
      if (want != val[v]) {
        if (want) mark_new(v);
        peel(v, want - val[v]);
        ++changes;
      }
    }
    unresolved.clear();
    unresolved_ids.clear();
    if (resolving) add_unresolved_elements();
    return changes;
  }
};

// ----------------------------------------------------------------------------- protocol
struct Result {
  bool success = false, zero = false;
  int rounds = 0;
  double first_bits = 0, residual_bits = 0, residual_block_bits = 0, residual_best_bits = 0;
  double finger_bits = 0, resolve_bits = 0;
  long bp_iters = 0;
  double secs = 0;
};

static double finger_bits(const std::vector<int32_t> &delta, uint32_t finger_s) {
  double ones = 0;
  for (int32_t b : delta) ones += b;
  if (ones < 1 || finger_s <= 1) return 0;
  double load = ones / finger_s;
  std::map<int, double> pmf{{0, 1.0 - load}, {1, load}};
  return rans_bits(pmf, delta, 1) + 32;
}

static Result run_protocol(const Params &P, const Instance &I, long block_rows) {
  Result R;
  Shared S;
  S.r = I.y;
  long W = window_of(P);
  long bulk = P.matrix == "uniform" ? P.l : P.l - W + 1;
  double mu_b = (double)P.dB * P.k / bulk, mu_a = (double)P.dA * P.k / bulk;
  R.first_bits = P.l * first_message_bits_per_counter(mu_b, mu_a);

  double fail = P.failure_rate / std::max(1L, P.dB);
  auto [fs, fl] = signature_length((double)P.dA, (double)P.dB, fail);
  uint64_t fseed = mix(P.seed ^ 0xF1F1), rseed = mix(P.seed ^ 0x2E2E);

  MPParty mpA, mpB;
  BPParty bpA, bpB;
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
    bpA.init(I, S, -1, P.dA, fs, fl, fseed, rseed);
    bpB.init(I, S, +1, P.dB, fs, fl, fseed, rseed);
    bpA.setup(P, block_rows);
    bpB.setup(P, block_rows);
    alis = &bpA; bela = &bpB;
  }
  auto residual_zero = [&]() {
    for (int32_t v : S.r)
      if (v) return false;
    return true;
  };
  enum { AVOID, RESOLVE, FINISHED } status = AVOID;
  if (P.resolving_round < 0) { alis->enter_resolving(); bela->enter_resolving(); status = RESOLVE; }
  int comm_rounds = 0, actual = 0, round_in_resolve = 0;
  bool party_is_bob = false;
  std::vector<int32_t> last_sent;
  while (!residual_zero() && comm_rounds < P.max_rounds && status != FINISHED) {
    actual = std::max(actual, comm_rounds + 1);
    party_is_bob = !party_is_bob;
    Party &dec = party_is_bob ? *bela : *alis;
    Party &oth = party_is_bob ? *alis : *bela;
    last_sent = S.r;  // the residual this party received
    dec.decode();
    if (residual_zero() && dec.unresolved.empty()) break;
    // CommonSense codes the whole residual with one fitted Skellam. Alternatives, any of which a
    // sender may pick per message (2 bits to say which): block-adaptive coding of the residual,
    // or of its change since the residual the sender received (both sides hold that one; not
    // available for the first residual message, since Alice never saw y).
    {
      double g = residual_bits_global(S.r);
      double best = g;
      for (long b : {block_rows, 4 * block_rows, 1024L}) {
        best = std::min(best, residual_bits_blocks(S.r, b));
        if (comm_rounds > 0) {
          std::vector<int32_t> diff(S.r.size());
          for (size_t j = 0; j < diff.size(); ++j) diff[j] = S.r[j] - last_sent[j];
          best = std::min(best, residual_bits_blocks(diff, b));
        }
      }
      R.residual_bits += g;
      R.residual_block_bits += residual_bits_blocks(S.r, block_rows);
      R.residual_best_bits += best + 2;
    }
    auto delta = dec.update_fingerprints();
    R.finger_bits += finger_bits(delta, fs);
    oth.load_fingerprints(delta);
    if (!dec.unresolved.empty()) {
      double cost = dec.unresolved.size() * (double)(log2_ceil(fs) + fl);
      int extra = 1;
      size_t nu = dec.unresolved.size();
      int coll = oth.resolve_collision(dec);
      if (coll > 0) { cost += nu; extra = 2; }
      R.resolve_bits += cost;
      actual = std::max(actual, comm_rounds + extra + 1);
    }
    if (!dec.has_new_elements() || comm_rounds == P.resolving_round) {
      if (status == AVOID) {
        status = RESOLVE;
        alis->enter_resolving();
        bela->enter_resolving();
      }
      if (!dec.has_new_elements() && round_in_resolve >= 2) status = FINISHED;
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
            for (int t = 0; t < I.k; ++t) lo = std::min(lo, pp->row_of(v, t));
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
  R.rounds = actual;
  R.zero = residual_zero();
  bool ok = true;
  for (long v = 0; v < (long)alis->val.size() && ok; ++v)
    ok = (alis->val[v] != 0) == (I.type[alis->elems[v]] == A_ONLY);
  for (long v = 0; v < (long)bela->val.size() && ok; ++v)
    ok = (bela->val[v] != 0) == (I.type[bela->elems[v]] == B_ONLY);
  R.success = ok;
  R.bp_iters = bpA.iters_total + bpB.iters_total;
  return R;
}

// ============================================================================= proto=fresh
// Protocol redesign (twoway/archive/protocol). Message 1 is CommonSense's first message (a sketch of the
// sender's whole set on the instance matrix, same cost model). Every later message is a FRESH
// sketch of the sender's believed intersection I_s = S_s \ X_s (own set minus own committed
// uniques) on a new public matrix (seeded by the message index) whose size is chosen for the
// expected number of remaining differences, coded exactly like the first message (mod-q + BCH
// tuned for the Skellam difference) against the receiver's sketch of I_r. The receiver decodes
// w = M_t 1_{I_r} - T_t = M_t (1_{I_r \ I_s} - 1_{I_s \ I_r}) over its own uncommitted elements,
// with soft information (extrinsic LLRs) carried over from all earlier sketches as the prior.
// When the sender believes it has no misses (|X_s| = d_s), the receiver's problem is one-way, so
// the sketch uses a coupled matrix and the receiver runs exact peeling + BP: this is where
// spatial coupling works. A zero residual (w = M_t 1_{X_new}) ends the protocol; the receiver then
// checks its commits against the sender's fingerprints (CommonSense's SMF signature lengths and
// (finger, finger2) pairs, cost model unchanged) to catch common hallucinations, which no linear
// sketch can detect. Every bit is counted: sketches, headers, fingerprints, pairs, acks.
struct SketchSpec {
  long l = 0;
  int k = 5;
  long W = 0;
  bool sc = false, tle = false;
  uint64_t salt = 0;
};

static void spec_rows(const SketchSpec &S, uint64_t key, int32_t *out) {
  Rng rng((key ^ S.salt) * 0x9E3779B97F4A7C15ULL ^ 0xD1B54A32D192ED03ULL);
  long base = 0, range = S.l;
  if (S.sc) { base = (long)rng.below(S.l - S.W + 1); range = S.W; }
  for (int t = 0; t < S.k; ++t) {
    while (true) {
      int32_t r = (int32_t)(base + ((S.tle && t == 0) ? 0 : (long)rng.below(range)));
      bool dup = false;
      for (int u = 0; u < t; ++u) dup |= out[u] == r;
      if (!dup) { out[t] = r; break; }
    }
  }
}

// Exact peeling for a noiseless one-way view w = M x (x >= 0 binary). dec: 0 undecided, 1 absent,
// 2 present. w is updated to the residual. Rows that are inconsistent (noise) are skipped.
static void peel_exact(long l, int K, long n, const std::vector<int32_t> &rows, std::vector<int32_t> &w,
                       std::vector<int8_t> &dec) {
  std::vector<int64_t> rs(l + 1, 0);
  for (long i = 0; i < n * K; ++i) rs[rows[i] + 1]++;
  for (long j = 0; j < l; ++j) rs[j + 1] += rs[j];
  std::vector<int32_t> re(rs.back());
  {
    std::vector<int64_t> fill(rs.begin(), rs.end() - 1);
    for (long i = 0; i < n * K; ++i) re[fill[rows[i]]++] = (int32_t)(i / K);
  }
  std::vector<int32_t> und(l);
  for (long j = 0; j < l; ++j) und[j] = (int32_t)(rs[j + 1] - rs[j]);
  std::vector<int32_t> q;
  for (long j = 0; j < l; ++j) q.push_back((int32_t)j);
  while (!q.empty()) {
    int32_t j = q.back();
    q.pop_back();
    if (und[j] == 0) continue;
    int mode = w[j] == 0 ? 1 : (w[j] == und[j] ? 2 : 0);
    if (!mode) continue;
    for (int64_t p = rs[j]; p < rs[j + 1]; ++p) {
      int32_t v = re[p];
      if (dec[v]) continue;
      dec[v] = (int8_t)mode;
      for (int t = 0; t < K; ++t) {
        int32_t r = rows[(size_t)v * K + t];
        und[r]--;
        if (mode == 2) w[r]--;
        q.push_back(r);
      }
    }
  }
}

// Sum-product BP over n candidates (rows: n x K), view w = own - other, other side's elements as
// per-row Poisson noise. Same row DP / damping / stopping rule as BPParty. tot = posterior LLR.
static int bp_generic(long l, int K, long n, const std::vector<int32_t> &rows, const std::vector<int32_t> &w,
                      const std::vector<double> &prior, const std::vector<double> &noise, const Params &P,
                      int max_iters, std::vector<double> &tot, const std::vector<int8_t> *sgn = nullptr) {
  // Signed variables: candidate v contributes sgn[v] * x_v (x_v in {0,1}) to every one of its
  // rows; the other side's elements contribute -Poisson(noise[j]). Within a row, negative edges are
  // processed first so prefix sums can be pruned.
  const double CL = 30.0;
  tot.assign(n, 0.0);
  for (long v = 0; v < n; ++v) tot[v] = prior[v];
  if (n == 0) return 0;
  auto sg = [&](long v) { return sgn ? (int)(*sgn)[v] : 1; };
  std::vector<int64_t> rs(l + 1, 0);
  for (long i = 0; i < n * K; ++i) rs[rows[i] + 1]++;
  for (long j = 0; j < l; ++j) rs[j + 1] += rs[j];
  std::vector<int64_t> re(rs.back());
  std::vector<int32_t> nneg(l, 0);
  {
    std::vector<int64_t> fill(rs.begin(), rs.end() - 1);
    for (int pass = 0; pass < 2; ++pass)
      for (long i = 0; i < n * K; ++i) {
        bool neg = sg(i / K) < 0;
        if (neg != (pass == 0)) continue;
        re[fill[rows[i]]++] = i;
        if (neg) nneg[rows[i]]++;
      }
  }
  std::vector<float> q2c((size_t)n * K), c2v((size_t)n * K, 0.f);
  for (long v = 0; v < n; ++v) {
    float p = (float)(1.0 / (1.0 + std::exp(-std::max(-CL, std::min(CL, prior[v])))));
    for (int t = 0; t < K; ++t) q2c[(size_t)v * K + t] = p;
  }
  std::vector<double> pre, suf, pois;
  int stable = 0, it = 0;
  for (; it < max_iters; ++it) {
    for (long j = 0; j < l; ++j) {
      int64_t s0 = rs[j], s1 = rs[j + 1];
      long deg = (long)(s1 - s0);
      if (deg == 0) continue;
      int ng = nneg[j];
      int npos = (int)deg - ng;
      int wj = w[j];
      double mu = noise[j];
      int nmax = (int)std::ceil(mu + 6 * std::sqrt(mu) + 4);
      nmax = std::max(nmax, -wj + 4);
      if (wj > npos) wj = npos;
      // values in [LO, HI]; index = value - LO
      int LO = -(nmax + ng) - 1, HI = wj + ng + nmax + 1;
      if (wj < -(nmax + ng)) { for (int64_t p = s0; p < s1; ++p) c2v[re[p]] = 0.f; continue; }
      int R = HI - LO + 1;
      pois.assign(nmax + 1, 0.0);
      for (int x = 0; x <= nmax; ++x)
        pois[x] = std::exp(-mu + (x ? x * std::log(std::max(mu, 1e-300)) : 0.0) - std::lgamma(x + 1.0));
      pre.assign((size_t)(deg + 1) * R, 0.0);
      suf.assign((size_t)(deg + 1) * R, 0.0);
      for (int x = 0; x <= nmax; ++x) pre[-x - LO] = pois[x];
      for (long t = 0; t < deg; ++t) {
        int64_t e = re[s0 + t];
        double q = q2c[e];
        int s = sg(e / K);
        const double *c = &pre[t * R];
        double *nx = &pre[(t + 1) * R];
        double mx = 0;
        for (int i = 0; i < R; ++i) {
          int src = i - s;
          nx[i] = c[i] * (1 - q) + ((src >= 0 && src < R) ? c[src] * q : 0.0);
          mx = std::max(mx, nx[i]);
        }
        if (mx > 0) for (int i = 0; i < R; ++i) nx[i] /= mx;
      }
      suf[deg * R + (0 - LO)] = 1.0;
      for (long t = deg - 1; t >= 0; --t) {
        int64_t e = re[s0 + t];
        double q = q2c[e];
        int s = sg(e / K);
        const double *c = &suf[(t + 1) * R];
        double *nx = &suf[t * R];
        double mx = 0;
        for (int i = 0; i < R; ++i) {
          int src = i - s;
          nx[i] = c[i] * (1 - q) + ((src >= 0 && src < R) ? c[src] * q : 0.0);
          mx = std::max(mx, nx[i]);
        }
        if (mx > 0) for (int i = 0; i < R; ++i) nx[i] /= mx;
      }
      for (long t = 0; t < deg; ++t) {
        int64_t e = re[s0 + t];
        int s = sg(e / K);
        const double *A = &pre[t * R], *B = &suf[(t + 1) * R];
        // P(prefix + suffix = target): sum over prefix value a (index ia), suffix = target - a
        auto at = [&](int target) {
          double acc = 0;
          for (int ia = 0; ia < R; ++ia) {
            if (A[ia] == 0) continue;
            int a = ia + LO;
            int ib = target - a - LO;
            if (ib < 0 || ib >= R) continue;
            acc += A[ia] * B[ib];
          }
          return acc;
        };
        double m0 = at(wj), m1 = at(wj - s);
        double L;
        if (m1 <= 0 && m0 <= 0) L = 0;
        else if (m1 <= 0) L = -CL;
        else if (m0 <= 0) L = CL;
        else L = std::max(-CL, std::min(CL, std::log(m1) - std::log(m0)));
        c2v[e] = (float)L;
      }
    }
    double max_change = 0;
    for (long v = 0; v < n; ++v) {
      double s = prior[v];
      for (int t = 0; t < K; ++t) s += c2v[(size_t)v * K + t];
      max_change = std::max(max_change, std::fabs(std::max(-CL, std::min(CL, s)) - std::max(-CL, std::min(CL, tot[v]))));
      tot[v] = s;
      for (int t = 0; t < K; ++t) {
        double p = 1.0 / (1.0 + std::exp(-(s - c2v[(size_t)v * K + t])));
        float &q = q2c[(size_t)v * K + t];
        q = (float)(P.bp_damp * q + (1 - P.bp_damp) * p);
      }
    }
    if (it > 0 && max_change < P.bp_tol) ++stable; else stable = 0;
    if (it + 1 >= P.bp_min_iters && stable >= P.bp_stable) { ++it; break; }
  }
  return it;
}

struct FParty {
  int sign = 1;
  long d = 0;
  std::vector<int32_t> elems;
  std::vector<uint8_t> com, blockf, fingered;
  std::vector<double> ext;
  std::vector<double> bel;  // last posterior LLR of "is my unique"
  std::vector<uint8_t> other_fingers;
  std::vector<std::vector<int32_t>> my_fingers;  // finger -> committed locals already fingerprinted
  long ncom = 0;
};

static double logit(double p) { return std::log(p / (1 - p)); }

static Result run_fresh(const Params &P, const Instance &I, long block_rows_first) {
  Result R;
  FParty pa, pb;
  pa.sign = -1; pa.d = P.dA;
  pb.sign = +1; pb.d = P.dB;
  for (long e = 0; e < I.N; ++e) {
    if (I.type[e] != B_ONLY) pa.elems.push_back((int32_t)e);
    if (I.type[e] != A_ONLY) pb.elems.push_back((int32_t)e);
  }
  double fail = P.failure_rate / std::max(1L, P.dB);
  auto [fs, fl] = signature_length((double)P.dA, (double)P.dB, fail);
  uint64_t fseed = mix(P.seed ^ 0xF1F1), rseed = mix(P.seed ^ 0x2E2E);
  auto finger = [&](int32_t g) { return (uint32_t)(((__uint128_t)mix(I.key[g] ^ fseed) * fs) >> 64); };
  auto rhash = [&](int32_t g) {
    uint64_t h = mix(I.key[g] ^ rseed);
    return fl >= 64 ? h : (h & ((1ULL << fl) - 1));
  };
  for (FParty *p : {&pa, &pb}) {
    size_t n = p->elems.size();
    p->com.assign(n, 0);
    p->blockf.assign(n, 0);
    p->fingered.assign(n, 0);
    p->ext.assign(n, 0.0);
    p->bel.assign(n, 0.0);
    p->other_fingers.assign(fs, 0);
    p->my_fingers.assign(fs, {});
  }
  bool alice_first = P.first_sender == 1 ? true : P.first_sender == 2 ? false : P.dA <= P.dB;
  FParty *snd = alice_first ? &pa : &pb, *rcv = alice_first ? &pb : &pa;

  SketchSpec spec;
  spec.l = P.l; spec.k = P.k; spec.W = window_of(P); spec.sc = P.matrix != "uniform";
  spec.tle = spec.sc && P.offsets == "tle"; spec.salt = 0;
  // geometry of the current message: base (instance matrix M1 or a fresh spec) + chain of row folds
  bool base_m1 = true;
  std::vector<std::vector<int32_t>> folds;
  long curL = spec.l;
  int kind = 0;                  // 0 first message, 1 fresh sketch, 2 folded residual
  std::vector<int32_t> last_res; // sender's residual on the previous geometry
  // 3-step check parameters from public counts: minimise expected bits of V1 + V2 + long pairs
  auto choose_c = [&](double dF, double dT, double fl3, double &c1b, double &c2b) {
    double best = INFINITY;
    c1b = 4; c2b = 16;
    for (double c1 : {0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0})
      for (double c2 : {2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0}) {
        double fs1 = c1 * dF, p1 = 1 - std::exp(-dF / fs1);
        double s1 = dT * p1, fs2 = std::max(1.0, c2 * s1), p2 = 1 - std::exp(-std::max(1.0, s1) / fs2);
        double cost = fs1 * bin_entropy(p1) + fs2 * bin_entropy(p2) + dF * p2 * (std::log2(fs2) + fl3);
        if (cost < best) { best = cost; c1b = c1; c2b = c2; }
      }
  };
  bool v1_valid = false;         // fp_mode 3: V1 of the sender's commits attached to this sketch
  FParty *v1_party = nullptr;
  uint32_t v1_fs1 = 1;
  double v1_c2 = 16;
  uint64_t v1_seed = 0;
  bool exact = false;           // receiver may assume no noise (sender believes it is complete)
  double est_recv = (double)rcv->d, est_send = (double)snd->d;  // sender's estimates for coder tuning
  int msgs = 0;
  bool done = false;
  std::vector<int32_t> crow;
  while (true) {
    FParty &s = *snd, &r = *rcv;
    ++msgs;
    const int K = spec.k;
    const long L = curL;
    // ---------------- sender: sketch (cost), header, fingerprint delta
    long true_recv = 0, true_send = 0;  // |I_r \ I_s|, |I_s \ I_r|
    {
      std::vector<uint8_t> inS(I.N, 0), inR(I.N, 0);
      for (size_t v = 0; v < s.elems.size(); ++v) if (!s.com[v]) inS[s.elems[v]] = 1;
      for (size_t v = 0; v < r.elems.size(); ++v) if (!r.com[v]) inR[r.elems[v]] = 1;
      for (long e = 0; e < I.N; ++e) { true_recv += inR[e] && !inS[e]; true_send += inS[e] && !inR[e]; }
    }
    double sk_bits;
    if (kind == 2) {
      // folded residual: the sender knows it exactly -> CommonSense's residual coder (rANS under a
      // fitted Skellam) or the block-adaptive variant, whichever is cheaper (+2 bits to say which)
      std::vector<int32_t> fr(L, 0);
      const std::vector<int32_t> &fm = folds.back();
      for (size_t j = 0; j < last_res.size(); ++j) fr[fm[j]] += last_res[j];
      double best = residual_bits_global(fr);
      long b0 = std::max(256L, L / 64);
      for (long b : {b0, 4 * b0, 1024L}) best = std::min(best, residual_bits_blocks(fr, std::min(b, L)));
      sk_bits = best + 2;
    } else {
      long bulk = spec.sc && folds.empty() ? L - spec.W + 1 : L;
      double mr = K * std::max(est_recv, (double)true_recv) / bulk, ms = K * std::max(est_send, (double)true_send) / bulk;
      sk_bits = L * first_message_bits_per_counter(mr, ms);
      if (!std::isfinite(sk_bits)) sk_bits = L * 32.0;
    }
    if (msgs == 1) R.first_bits += sk_bits;
    else { R.residual_bits += sk_bits + P.header_bits; R.residual_block_bits = R.residual_bits; R.residual_best_bits = R.residual_bits; }
    v1_valid = false;
    if (P.fp_mode == 3 && exact && msgs > 1 && s.ncom > 0) {
      // the receiver's decode is one-way and likely the last: attach step A of the check
      double dF = (double)s.ncom, dT = (double)std::max(1L, r.d);
      double fl3 = std::ceil(-std::log2(fail) + std::log2(std::max(dF, dT)));
      double c1b;
      choose_c(dF, dT, fl3, c1b, v1_c2);
      v1_fs1 = (uint32_t)std::ceil(c1b * dF);
      v1_seed = mix(fseed ^ 0x1111 ^ (uint64_t)msgs);
      std::vector<int32_t> V1(v1_fs1, 0);
      for (size_t v = 0; v < s.elems.size(); ++v)
        if (s.com[v]) V1[(uint32_t)(((__uint128_t)mix(I.key[s.elems[v]] ^ v1_seed) * v1_fs1) >> 64)] = 1;
      R.finger_bits += finger_bits(V1, v1_fs1);
      v1_valid = true;
      v1_party = &s;
    }
    if (fs > 1 && P.fp_mode == 0) {
      std::vector<int32_t> delta(fs, 0);
      bool any = false;
      for (size_t v = 0; v < s.elems.size(); ++v) {
        if (!s.com[v] || s.fingered[v]) continue;
        s.fingered[v] = 1;
        uint32_t f = finger(s.elems[v]);
        s.my_fingers[f].push_back((int32_t)v);
        if (!r.other_fingers[f]) { delta[f] = 1; r.other_fingers[f] = 1; any = true; }
      }
      if (any) R.finger_bits += finger_bits(delta, fs);
    }
    // ---------------- receiver: view, decode
    std::vector<int32_t> w(L, 0);
    std::vector<int32_t> tmp(K);
    auto rows_of = [&](int32_t g, int32_t *out) {
      if (base_m1) for (int t = 0; t < K; ++t) out[t] = I.cols[(size_t)g * I.k + t];
      else spec_rows(spec, I.key[g], out);
      for (const auto &fm : folds)
        for (int t = 0; t < K; ++t) out[t] = fm[out[t]];
    };
    for (size_t v = 0; v < r.elems.size(); ++v)
      if (!r.com[v]) { rows_of(r.elems[v], tmp.data()); for (int t = 0; t < K; ++t) w[tmp[t]] += 1; }
    for (size_t v = 0; v < s.elems.size(); ++v)
      if (!s.com[v]) { rows_of(s.elems[v], tmp.data()); for (int t = 0; t < K; ++t) w[tmp[t]] -= 1; }
    // candidates: own uncommitted elements (sign +1: "is my unique") and, with uncommit=1, own
    // committed elements (sign -1: "was a false positive, is actually common")
    std::vector<int32_t> cand;
    std::vector<int8_t> csg;
    for (size_t v = 0; v < r.elems.size(); ++v) {
      if (r.blockf[v]) continue;
      if (!r.com[v]) { cand.push_back((int32_t)v); csg.push_back(1); }
      else if (P.uncommit && r.bel[v] < P.uncommit_max_bel) { cand.push_back((int32_t)v); csg.push_back(-1); }
    }
    long nc = (long)cand.size();
    long nneg_c = 0;
    for (int8_t x : csg) nneg_c += x < 0;
    crow.resize((size_t)nc * K);
    for (long i = 0; i < nc; ++i) rows_of(r.elems[cand[i]], &crow[(size_t)i * K]);
    double m_own = std::max(1.0, (double)(r.d - r.ncom));
    double pi = std::min(0.5, std::max(1e-9, m_own / std::max(1L, nc - nneg_c)));
    std::vector<double> prior(nc);
    for (long i = 0; i < nc; ++i)
      prior[i] = csg[i] > 0 ? logit(pi) + r.ext[cand[i]] : -std::min(r.bel[cand[i]], P.uncommit_cap);
    std::vector<double> tot(nc, 0.0);
    std::vector<int8_t> dec(nc, 0);
    std::vector<int32_t> wres = w;
    if (exact && P.peel && nneg_c == 0) peel_exact(L, K, nc, crow, wres, dec);
    {
      std::vector<int32_t> sub;
      for (long i = 0; i < nc; ++i) if (!dec[i]) sub.push_back((int32_t)i);
      long ns = (long)sub.size();
      std::vector<int32_t> srow((size_t)ns * K);
      std::vector<double> sprior(ns), stot;
      std::vector<int8_t> ssg(ns);
      for (long i = 0; i < ns; ++i) {
        for (int t = 0; t < K; ++t) srow[(size_t)i * K + t] = crow[(size_t)sub[i] * K + t];
        sprior[i] = prior[sub[i]];
        ssg[i] = csg[sub[i]];
      }
      std::vector<double> noise(L, P.exact_noise);
      if (!exact) {
        long blk = msgs == 1 ? block_rows_first : ((spec.sc && folds.empty()) ? std::max(64L, spec.W / 4) : std::max(256L, L / 64));
        blk = std::min(blk, L);
        for (long lo = 0; lo < L; lo += blk) {
          long hi = std::min(L, lo + blk);
          double m, sv;
          mean_var(wres, lo, hi, m, sv);
          double muN = std::max(P.exact_noise, (sv - m) / 2);
          for (long j = lo; j < hi; ++j) noise[j] = muN;
        }
      }
      int iters = msgs == 1 ? P.bp_iters : (spec.sc ? P.ow_iters : P.bp_iters);
      if (kind == 2 && P.verbose > 2) {
        // sanity: the receiver's view must equal the folded residual (up to sign)
        std::vector<int32_t> fr(L, 0);
        for (size_t j = 0; j < last_res.size(); ++j) fr[folds.back()[j]] += last_res[j];
        long bad = 0;
        for (long j = 0; j < L; ++j) bad += fr[j] != -w[j];
        fprintf(stderr, "  fold check: %ld mismatching rows\n", bad);
      }
      if (ns > 0) R.bp_iters += bp_generic(L, K, ns, srow, wres, sprior, noise, P, iters, stot, &ssg);
      for (long i = 0; i < nc; ++i) tot[i] = dec[i] == 2 ? 30.0 : dec[i] == 1 ? -30.0 : 0.0;
      for (long i = 0; i < ns; ++i) tot[sub[i]] = stot[i];
    }
    // commit / un-commit: prefer the flips with LLR > 0 if they zero the residual (zero residual =>
    // the believed intersections agree w.h.p.), else only the confident ones
    auto residual_with = [&](double thr, std::vector<int32_t> &res) {
      res = w;
      long z = 0;
      for (long i = 0; i < nc; ++i)
        if (tot[i] > thr) for (int t = 0; t < K; ++t) res[crow[(size_t)i * K + t]] -= csg[i];
      for (int32_t x : res) z += x != 0;
      return z;
    };
    std::vector<int32_t> res;
    double thr = 0.0;
    long nz = residual_with(thr, res);
    // a one-way decode that does not reach zero residual is stuck (below threshold): commit only
    // very confident flips there, so a failed decode does not poison later rounds with FPs
    if (nz != 0) { thr = exact ? P.tau_exact : P.tau; nz = residual_with(thr, res); }
    long newc = 0, uncom = 0;
    for (long i = 0; i < nc; ++i) {
      int32_t v = cand[i];
      if (csg[i] > 0) {
        r.ext[v] = std::max(-40.0, std::min(40.0, r.ext[v] + (tot[i] - prior[i])));
        r.bel[v] = tot[i];
        if (tot[i] > thr) { r.com[v] = 1; r.ncom++; ++newc; }
      } else {
        r.bel[v] = -tot[i];
        if (tot[i] > thr) {
          r.com[v] = 0; r.ncom--; ++uncom;
          r.ext[v] = std::max(-40.0, std::min(40.0, -tot[i] - logit(pi)));
        }
      }
    }
    if (P.verbose > 1) {
      long fp = 0, miss = 0;
      uint8_t mine = r.sign > 0 ? B_ONLY : A_ONLY;
      for (size_t v = 0; v < r.elems.size(); ++v) {
        bool u = I.type[r.elems[v]] == mine;
        fp += r.com[v] && !u;
        miss += !r.com[v] && u;
      }
      long rsum = 0;
      for (int32_t x : res) rsum += std::abs(x);
      fprintf(stderr, "  msg %d(kind %d) -> %s: l=%ld k=%d %s exact=%d true(recv=%ld send=%ld) cost=%.0f | +%ld -%ld commits (fp %ld, miss %ld) resid nz=%ld sum=%ld\n",
              msgs, kind, r.sign > 0 ? "Bob" : "Alice", L, K, (spec.sc && folds.empty()) ? "sc" : "uni", (int)exact, true_recv, true_send,
              sk_bits, newc, uncom, fp, miss, nz, rsum);
    }
    if (nz == 0 && (P.fp_mode == 2 || P.fp_mode == 3)) {
      // Three-step disjointness check of the two committed sets (detects common hallucinations,
      // which no linear sketch can see). F = fingerprinted party, T = testing party.
      //  A F->T: bit vector V1 of h1 over F's commits (fs1 = c1 |X_F| bins)
      //  B T->F: bit vector V2 of h2 over T's survivors S1 = {u in X_T : V1[h1(u)]} (fs2 = c2 |S1|)
      //  C F->T: (h2 bin, long hash) for F's survivors R2 = {v in X_F : V2[h2(v)]}
      //  D T->F: one bit per pair (collision or not)
      // fp_mode 3: when the last sketch was one-way, its sender s attached A (F = s), so the
      // check starts at B with r's "done". Otherwise F = r and A carries r's "done".
      bool pre = P.fp_mode == 3 && v1_valid && v1_party == &s;
      FParty &F = pre ? s : r, &T = pre ? r : s;
      int coll = 0;
      size_t nS1 = 0, nR2 = 0;
      double dF = (double)F.ncom, dT = (double)T.ncom;
      double fl3 = std::ceil(-std::log2(fail) + std::log2(std::max(1.0, std::max(dF, dT))));
      ++msgs;  // A (F = r: done + V1) or B (T = r: done + V2)
      R.resolve_bits += 8;
      if (F.ncom > 0 && T.ncom > 0) {
        double c1b, c2b;
        uint32_t fs1;
        if (pre) { fs1 = v1_fs1; c2b = v1_c2; c1b = 0; }
        else { choose_c(dF, dT, fl3, c1b, c2b); fs1 = (uint32_t)std::ceil(c1b * dF); }
        uint64_t sd1 = pre ? v1_seed : mix(fseed ^ 0x1111 ^ (uint64_t)msgs), sd2 = mix(fseed ^ 0x2222), sd3 = mix(rseed ^ 0x3333);
        auto H = [&](uint64_t sd, uint32_t m, int32_t g) { return (uint32_t)(((__uint128_t)mix(I.key[g] ^ sd) * m) >> 64); };
        std::vector<int32_t> V1(fs1, 0);
        for (size_t v = 0; v < F.elems.size(); ++v) if (F.com[v]) V1[H(sd1, fs1, F.elems[v])] = 1;
        if (!pre) { R.finger_bits += finger_bits(V1, fs1); ++msgs; R.resolve_bits += 8; }  // A sent; B follows
        std::vector<int32_t> S1;
        for (size_t u = 0; u < T.elems.size(); ++u) if (T.com[u] && V1[H(sd1, fs1, T.elems[u])]) S1.push_back((int32_t)u);
        nS1 = S1.size();
        if (!S1.empty()) {
          uint32_t fs2 = (uint32_t)std::max(2.0, std::ceil(c2b * S1.size()));
          std::vector<int32_t> V2(fs2, 0);
          std::unordered_map<uint32_t, std::vector<int32_t>> byb;
          for (int32_t u : S1) { uint32_t b = H(sd2, fs2, T.elems[u]); V2[b] = 1; byb[b].push_back(u); }
          R.finger_bits += finger_bits(V2, fs2);
          std::vector<int32_t> R2;
          for (size_t v = 0; v < F.elems.size(); ++v) if (F.com[v] && V2[H(sd2, fs2, F.elems[v])]) R2.push_back((int32_t)v);
          nR2 = R2.size();
          if (!R2.empty()) {
            ++msgs;  // C
            R.resolve_bits += 8 + R2.size() * (double)(log2_ceil(fs2) + fl3);
            uint64_t mask = fl3 >= 64 ? ~0ULL : ((1ULL << (int)fl3) - 1);
            for (int32_t v : R2) {
              uint64_t hv = mix(I.key[F.elems[v]] ^ sd3) & mask;
              for (int32_t u : byb[H(sd2, fs2, F.elems[v])]) {
                if (!T.com[u] || (mix(I.key[T.elems[u]] ^ sd3) & mask) != hv) continue;
                T.com[u] = 0; T.ncom--; T.blockf[u] = 1;
                F.com[v] = 0; F.ncom--; F.blockf[v] = 1;
                ++coll;
                break;
              }
            }
            ++msgs;  // D
            R.resolve_bits += 8 + R2.size();
          }
        }
      }
      if (P.verbose > 1) fprintf(stderr, "  final(3-step%s): S1 %zu R2 %zu collisions %d\n", pre ? ", V1 pre-sent" : "", nS1, nR2, coll);
      done = true;
      break;
    }
    if (nz == 0 && P.fp_mode == 1) {
      // r: done + fingerprints of all its commits; s: (finger, finger2) pairs of its commits that
      // hit them; r: collision bits if any. Signature lengths from the SMF optimiser with
      // bma = |fingerprinted set|, amb = |tested set|, as in two_party.cpp.
      ++msgs;
      R.resolve_bits += 8;
      int coll = 0;
      size_t npairs = 0;
      if (r.ncom > 0 && s.ncom > 0) {
        auto [fs2, fl2] = signature_length((double)s.ncom, (double)r.ncom, fail);
        uint64_t fseed2 = mix(fseed ^ 0xABCD), rseed2 = mix(rseed ^ 0xABCD);
        auto f2 = [&](int32_t g) { return (uint32_t)(((__uint128_t)mix(I.key[g] ^ fseed2) * fs2) >> 64); };
        auto h2 = [&, fl2 = fl2](int32_t g) {
          uint64_t h = mix(I.key[g] ^ rseed2);
          return fl2 >= 64 ? h : (h & ((1ULL << fl2) - 1));
        };
        std::vector<int32_t> bits(fs2, 0);
        std::unordered_map<uint32_t, std::vector<int32_t>> byf;
        for (size_t v = 0; v < r.elems.size(); ++v)
          if (r.com[v]) { uint32_t q = f2(r.elems[v]); bits[q] = 1; byf[q].push_back((int32_t)v); }
        R.finger_bits += finger_bits(bits, fs2);
        ++msgs;  // s -> r: pairs (or "none")
        std::vector<int32_t> pairs;
        for (size_t u = 0; u < s.elems.size(); ++u)
          if (s.com[u] && bits[f2(s.elems[u])]) pairs.push_back((int32_t)u);
        npairs = pairs.size();
        R.resolve_bits += 8 + pairs.size() * (double)(log2_ceil(fs2) + fl2);
        for (int32_t u : pairs) {
          uint64_t h = h2(s.elems[u]);
          for (int32_t v : byf[f2(s.elems[u])]) {
            if (!r.com[v] || h2(r.elems[v]) != h) continue;
            s.com[u] = 0; s.ncom--; s.blockf[u] = 1;
            r.com[v] = 0; r.ncom--; r.blockf[v] = 1;
            ++coll;
            break;
          }
        }
        if (coll > 0) { R.resolve_bits += pairs.size(); ++msgs; }
      }
      if (P.verbose > 1) fprintf(stderr, "  final: pairs %zu collisions %d\n", npairs, coll);
      done = true;
      break;
    }
    if (nz == 0) {
      // final message: done + (finger, finger2) pairs for own commits hitting the sender's fingerprints
      ++msgs;
      std::vector<int32_t> pairs;
      if (fs > 1)
        for (size_t v = 0; v < r.elems.size(); ++v)
          if (r.com[v] && r.other_fingers[finger(r.elems[v])]) pairs.push_back((int32_t)v);
      R.resolve_bits += 8 + pairs.size() * (double)(log2_ceil(fs) + fl);
      int coll = 0;
      for (int32_t v : pairs) {
        uint32_t f = finger(r.elems[v]);
        uint64_t h = rhash(r.elems[v]);
        for (int32_t u : s.my_fingers[f]) {
          if (!s.com[u] || rhash(s.elems[u]) != h) continue;
          s.com[u] = 0; s.ncom--; s.blockf[u] = 1;
          r.com[v] = 0; r.ncom--; r.blockf[v] = 1;
          ++coll;
          break;
        }
      }
      if (coll > 0) { R.resolve_bits += pairs.size(); ++msgs; }
      if (P.verbose > 1) fprintf(stderr, "  final: pairs %zu collisions %d\n", pairs.size(), coll);
      done = true;
      break;
    }
    if (msgs >= P.max_msgs) break;
    // ---------------- r becomes the sender: size the next sketch
    long m_self = std::max(0L, r.d - r.ncom), m_other = std::max(0L, s.d - s.ncom);
    long rsum = 0;
    for (int32_t x : res) rsum += std::abs(x);
    long res_est = (rsum + K - 1) / K;
    // the next receiver (s) decodes its own remaining uniques; r's misses are noise for it
    long u = std::max(std::max(m_other, res_est - m_self), 1L);
    bool ex = P.peel && m_self == 0;
    if (P.request && m_other == 0 && m_self > 0 && res_est <= m_self + 2) {
      // s believes it is complete and the residual is explained by r's own misses: a sketch from
      // r would give s nothing to decode. r sends a short request instead and s answers with a
      // fresh sketch sized for r's remaining elements (one-way for r).
      ++msgs;
      R.residual_bits += P.header_bits;
      R.residual_block_bits = R.residual_best_bits = R.residual_bits;
      if (msgs >= P.max_msgs) break;
      long ur = std::max(m_self, 1L);
      long ncr = 0;
      for (size_t v = 0; v < r.elems.size(); ++v) ncr += !r.com[v];
      double fr_ = std::pow(std::max(1.0, std::log2(M_E * ncr / (double)ur) / std::log2(M_E * 101.0)), P.f_pow);
      SketchSpec nx;
      nx.salt = mix(P.seed * 0x51ED27ULL + msgs * 0x9E37ULL + 177);
      nx.k = P.ow_k;
      nx.l = std::max(P.min_rows, (long)std::ceil(P.ow_ratio * ur * fr_) + P.add_rows);
      nx.sc = P.ow_matrix == "sc" && ur >= P.sc_min_u;
      nx.W = nx.sc ? std::max<long>(4L * nx.k, std::llround(P.ow_wfrac * nx.l)) : 0;
      nx.tle = nx.sc;
      if (nx.sc && nx.W >= nx.l) nx.sc = false;
      nx.k = (int)std::min<long>(nx.k, nx.l);
      spec = nx;
      base_m1 = false;
      folds.clear();
      curL = nx.l;
      kind = 1;
      exact = true;
      est_recv = (double)ur;
      est_send = 0;
      if (P.verbose > 1) fprintf(stderr, "  msg %d: request from %s\n", msgs, r.sign > 0 ? "Bob" : "Alice");
      continue;  // same sender/receiver pair: s sends to r again
    }
    long ncand_next = 0;
    for (size_t v = 0; v < s.elems.size(); ++v) ncand_next += !s.com[v];
    double f = std::pow(std::max(1.0, std::log2(M_E * ncand_next / (double)u) / std::log2(M_E * 101.0)), P.f_pow);
    // fold = cheap (rANS, sender knows it) but inherits the previous geometry's cancellations, so
    // only safe for one-way steps; fresh = re-randomised geometry, Slepian-Wolf coded
    bool use_fold = P.msg_type == "fold" ||
                    (P.msg_type == "auto" && ex && !(P.ow_matrix == "sc" && u >= P.sc_min_u)) ||
                    (P.msg_type == "auto_fold" && ex) ||
                    // hybrid: fold unless the noise (sender's misses) is a large share of the receiver's
                    // work; heavy-noise steps get a re-randomised fresh sketch
                    (P.msg_type == "hybrid" && (ex || m_self <= P.fold_max_noise * u));
    // a stalled decode (one-way decode that failed, or no flips at all) cannot be rescued by a
    // fold of the same geometry: its stopping set survives folding. Re-randomise instead.
    bool stalled = (exact && nz != 0) || (newc + uncom == 0);
    if (stalled && P.stall_fresh) use_fold = false;
    if (use_fold) {
      // fold the residual: public balanced random map of the current rows onto fewer rows
      double ratio = ex ? P.fold_ow_ratio : P.fold_ratio;
      long lnew = std::max(P.min_rows, (long)std::ceil(ratio * u * f + (ex ? 0.0 : P.fold_noise * m_self)) + P.add_rows);
      lnew = std::min(lnew, L);
      std::vector<int32_t> perm(L);
      for (long j = 0; j < L; ++j) perm[j] = (int32_t)j;
      Rng fr(mix(P.seed * 0x7F4A7C15ULL + msgs * 0x2545F491ULL + 99));
      for (long j = L - 1; j > 0; --j) std::swap(perm[j], perm[fr.below(j + 1)]);
      std::vector<int32_t> fm(L);
      for (long j = 0; j < L; ++j) fm[perm[j]] = (int32_t)(j % lnew);
      folds.push_back(std::move(fm));
      curL = lnew;
      kind = 2;
      last_res = res;
    } else {
      SketchSpec nx;
      nx.salt = mix(P.seed * 0x51ED27ULL + msgs * 0x9E37ULL + 77);
      double ratio = ex ? P.ow_ratio : P.rest_ratio;
      nx.k = ex ? P.ow_k : P.rest_k;
      nx.l = std::max(P.min_rows, (long)std::ceil(ratio * u * f + (ex ? 0.0 : P.rest_noise * m_self)) + P.add_rows);
      const std::string &mt = ex ? P.ow_matrix : P.rest_matrix;
      nx.sc = mt == "sc" && u >= P.sc_min_u;
      nx.W = nx.sc ? std::max<long>(4L * nx.k, std::llround((ex ? P.ow_wfrac : P.rest_wfrac) * nx.l)) : 0;
      nx.tle = nx.sc;
      if (nx.sc && nx.W >= nx.l) nx.sc = false;
      nx.k = (int)std::min<long>(nx.k, nx.l);
      spec = nx;
      base_m1 = false;
      folds.clear();
      curL = nx.l;
      kind = 1;
    }
    exact = ex;
    // coder tuning estimates for the next message (receiver = s): s's remaining, r's remaining
    est_recv = (double)u;
    est_send = (double)m_self;
    std::swap(snd, rcv);
  }
  R.rounds = msgs;
  R.zero = done;
  bool ok = true;
  for (size_t v = 0; v < pa.elems.size() && ok; ++v) ok = (pa.com[v] != 0) == (I.type[pa.elems[v]] == A_ONLY);
  for (size_t v = 0; v < pb.elems.size() && ok; ++v) ok = (pb.com[v] != 0) == (I.type[pb.elems[v]] == B_ONLY);
  R.success = ok;
  return R;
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
    else if (key == "decoder") P.decoder = v;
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
    else if (key == "proto") P.proto = v;
    else if (key == "tau") P.tau = std::stod(v);
    else if (key == "rest_ratio") P.rest_ratio = std::stod(v);
    else if (key == "rest_k") P.rest_k = std::stoi(v);
    else if (key == "rest_matrix") P.rest_matrix = v;
    else if (key == "rest_wfrac") P.rest_wfrac = std::stod(v);
    else if (key == "ow_ratio") P.ow_ratio = std::stod(v);
    else if (key == "ow_k") P.ow_k = std::stoi(v);
    else if (key == "ow_matrix") P.ow_matrix = v;
    else if (key == "ow_wfrac") P.ow_wfrac = std::stod(v);
    else if (key == "sc_min_u") P.sc_min_u = std::stol(v);
    else if (key == "min_rows") P.min_rows = std::stol(v);
    else if (key == "max_msgs") P.max_msgs = std::stoi(v);
    else if (key == "ow_iters") P.ow_iters = std::stoi(v);
    else if (key == "first_sender") P.first_sender = std::stoi(v);
    else if (key == "header_bits") P.header_bits = std::stoi(v);
    else if (key == "peel") P.peel = std::stoi(v);
    else if (key == "joint") P.joint = std::stoi(v);
    else if (key == "rest_noise") P.rest_noise = std::stod(v);
    else if (key == "fp_mode") P.fp_mode = std::stoi(v);
    else if (key == "uncommit") P.uncommit = std::stoi(v);
    else if (key == "uncommit_cap") P.uncommit_cap = std::stod(v);
    else if (key == "uncommit_max_bel") P.uncommit_max_bel = std::stod(v);
    else if (key == "tau_exact") P.tau_exact = std::stod(v);
    else if (key == "request") P.request = std::stoi(v);
    else if (key == "stall_fresh") P.stall_fresh = std::stoi(v);
    else if (key == "f_pow") P.f_pow = std::stod(v);
    else if (key == "add_rows") P.add_rows = std::stol(v);
    else if (key == "exact_noise") P.exact_noise = std::stod(v);
    else if (key == "msg_type") P.msg_type = v;
    else if (key == "fold_ratio") P.fold_ratio = std::stod(v);
    else if (key == "fold_ow_ratio") P.fold_ow_ratio = std::stod(v);
    else if (key == "fold_noise") P.fold_noise = std::stod(v);
    else if (key == "fold_max_noise") P.fold_max_noise = std::stod(v);
    else { fprintf(stderr, "unknown key %s\n", key.c_str()); exit(1); }
  }
  if (ratio > 0) P.l = std::lround(ratio * (P.dA + P.dB));
  if (P.matrix == "uniform") P.offsets = "-";
  return P;
}

int main(int argc, char **argv) {
  Params P = parse_args(argc, argv);
  if (P.proto == "calc") {
    // per-counter costs of a first message at load mu (each side) vs the information it carries
    // about the receiver's own set: coder bits, H(Skellam), H(Poisson), I = H(Sk) - H(Pois)
    double asym = P.dB > 0 ? (double)P.dA / P.dB : 1.0;
    for (double mu : {0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5}) {
      double c = first_message_bits_per_counter(mu, mu * asym);
      double hs = H_skellam(mu, mu * asym), hp = H_skellam(mu * asym, 0.0);
      double hpb = H_skellam(mu, 0.0);
      printf("mu=%.3f coder=%.3f Hsk=%.3f Hnoise=%.3f I=%.3f I/coder=%.3f I/Hsk=%.3f | oneway coder=%.3f H=%.3f\n", mu, c, hs, hp,
             hs - hp, (hs - hp) / c, (hs - hp) / hs, first_message_bits_per_counter(mu, 0.0), hpb);
    }
    return 0;
  }
  long W = window_of(P);
  long block_rows = P.block_rows > 0 ? P.block_rows
                                     : (P.matrix == "uniform" ? std::max(256L, P.l / 64) : std::max(64L, W / 4));
  std::atomic<int> next{0};
  std::mutex mu;
  int n_ok = 0, n_zero = 0, n_silent = 0;
  double s_total = 0, s_total_blk = 0, s_rounds = 0, s_secs = 0, s_iters = 0;
  double s_first = 0, s_res = 0, s_resb = 0, s_resbest = 0, s_fing = 0, s_resolve = 0, s_total_best = 0;
  auto worker = [&]() {
    Instance I;
    while (true) {
      int t = next.fetch_add(1);
      if (t >= P.trials) break;
      uint64_t s = P.seed * 1000003ULL + (uint64_t)t * 7919ULL + 17;
      build_instance(P, splitmix64(s), I);
      auto t0 = std::chrono::steady_clock::now();
      Result R = P.proto == "fresh" ? run_fresh(P, I, block_rows) : run_protocol(P, I, block_rows);
      R.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      std::lock_guard<std::mutex> g(mu);
      n_ok += R.success;
      n_zero += R.zero;
      n_silent += R.zero && !R.success;
      if (R.success) {
        double tot = R.first_bits + R.residual_bits + R.finger_bits + R.resolve_bits;
        double totb = R.first_bits + R.residual_block_bits + R.finger_bits + R.resolve_bits;
        double totbest = R.first_bits + R.residual_best_bits + R.finger_bits + R.resolve_bits;
        s_total += tot; s_total_blk += totb; s_total_best += totbest; s_resbest += R.residual_best_bits;
        s_first += R.first_bits; s_res += R.residual_bits; s_resb += R.residual_block_bits;
        s_fing += R.finger_bits; s_resolve += R.resolve_bits; s_rounds += R.rounds;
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
         "\"block_rows\":%ld,\"avg_bp_iters\":%.0f,\"avg_secs\":%.2f,"
         "\"proto\":\"%s\",\"tau\":%.2f,\"rest_ratio\":%.2f,\"rest_k\":%d,\"rest_matrix\":\"%s\",\"ow_ratio\":%.2f,"
         "\"ow_k\":%d,\"ow_matrix\":\"%s\",\"ow_wfrac\":%.3f,\"sc_min_u\":%ld,\"min_rows\":%ld,\"peel\":%d,\"seed\":%llu,"
         "\"msg_type\":\"%s\",\"fold_ratio\":%.2f,\"fold_ow_ratio\":%.2f,\"fold_noise\":%.2f,\"first_k\":%d,"
         "\"fp_mode\":%d,\"rest_noise\":%.2f,\"tau_exact\":%.2f,\"uncommit\":%d}\n",
         P.n_common, P.dA, P.dB, P.k, P.l, (double)P.l / (P.dA + P.dB), P.matrix.c_str(),
         P.matrix == "uniform" ? 0L : W, P.matrix == "uniform" ? 0.0 : (double)W / P.l, P.offsets.c_str(),
         P.decoder.c_str(), P.trials, n_ok, n_zero, n_silent, s_rounds / ok, s_total / ok, s_total / ok / 8000,
         s_total_blk / ok / 8000, s_first / ok / 8000, s_res / ok / 8000, s_resb / ok / 8000, s_fing / ok / 8000,
         s_resolve / ok / 8000, s_total_best / ok / 8000, s_resbest / ok / 8000, first_ideal / 8000, lb / 8000, (s_total / ok) / lb, (s_total_blk / ok) / lb, (s_total_best / ok) / lb,
         block_rows, s_iters / std::max(1, P.trials), s_secs / std::max(1, P.trials),
         P.proto.c_str(), P.tau, P.rest_ratio, P.rest_k, P.rest_matrix.c_str(), P.ow_ratio, P.ow_k,
         P.ow_matrix.c_str(), P.ow_wfrac, P.sc_min_u, P.min_rows, P.peel, (unsigned long long)P.seed,
         P.msg_type.c_str(), P.fold_ratio, P.fold_ow_ratio, P.fold_noise, P.k, P.fp_mode, P.rest_noise,
         P.tau_exact, P.uncommit);
  return 0;
}
