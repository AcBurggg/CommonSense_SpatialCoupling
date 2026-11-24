# One-way sketch: density evolution, bounds and degree design (theory notes)

*Layout (2026-11-23): code (`de.cpp`, `bounds.cpp`, `modq_probe.cpp`) and notes are in this folder; scripts are in `runs/` and result files in `raw/` (so `raw/x` below is `../raw/x` seen from `runs/`). Commands are run from inside `runs/` (tools of the folder, if any, as `python ../<tool>.py`). Development runs and logs were removed after a review, so a file marked not kept below is not in the folder; its outcome is in the text.*

Scope: the one-way SetX sketch `y = M x mod q` (x = 1_{B\A}, Bernoulli(p = d/n), Poisson row
loads, `l` rows, `r = l/d`), decoded by modulus-aware sum-product BP. `q = 0` in tables and files
means `q = infinity` (integer counters). Operating point `n/d = 101` (LB = 8.094 bits/element
asymptotically), unless noted. Everything here is single-threaded C++ in this directory.

## 0. Headline results (details and caveats in sections 2-8)

1. **Irregular column weights beat coupling for the raw binary sketch.** DE-optimised mix
   A3 = `kdist=2:0.2026,3:0.1270,5:0.5135,8:0.0053,20:0.0176,30:0.1340` (uncoupled, q = 2,
   no damping) decodes 3/3 at **l = 9.0d at d = 10K = 1.11 LB raw**, in 75 iterations; at d = 1K
   it is at the 50% point around 9.1-9.25d (residual errors are 1-2 degree-2 "twins", fixable).
   Best regular binary: 11.4d (1.41 LB); coupled k = 5 probe at d = 1K: 11d (1.37).
2. **Uncoupled BP thresholds (DE)**: q = 2 best k = 4-5, 11.4d (1.41 raw); q = 4 best k = 5,
   5.97d (1.48 raw); integer counters 4.7d at k = 8 and still falling with k.
3. **Coupled BP thresholds (DE)** reach the MAP region: q = 2, k = 5, 10% window: 9.63d total
   (bulk 8.82, counting bound 8.75), raw 1.19 / entropy-coded 1.06; integer k = 8, 5% window:
   <= 3.22d (bulk 3.09, counting 3.01), 1.04 LB with an ideal coder.
4. **Finite-size gaps**: none for uncoupled q = 2 at d = 1K; ~3-5% for irregular q = 2 at d = 1K,
   ~0-2% at 10K; large for anything with dense rows or a coupling wave: coupled q = 2 at d = 1K
   (11 vs 9.63), integer uniform at d = 10K (5.8 vs 4.76), coupled integer at d = 10K
   (4.4 vs 3.22).
5. **Bounds**: MAP threshold in [counting, first-moment] (table in section 4). The lead's
   Renyi-2 "bound" is not valid for k-regular columns (too pessimistic, badly so for small k).
   Raw mod-q potential: q = 2, 3, 4 at k = 8 reach 1.02-1.03 LB; q >= 8 wastes bits.
6. **Two-way first message**: the BP fixed point is unique (truth-initialised DE converges to
   the same point), so coupling cannot help there.
7. **Method warning**: textbook two-population DE is unstable for integer / large-q counters
   (fake threshold 7.07d for k = 8); a Nishimori-projected population dynamics fixes it.
   The same instability is the DE face of "undamped integer / mod-4 BP diverges".

## 1. Tools and method

| file | what |
|---|---|
| `bounds.cpp` / `runs/run_bounds.sh` | counting, Renyi-2 and full first-moment bounds (deterministic numerics) |
| `de.cpp` / `runs/de.sh` | population-dynamics DE: uniform (`mode=thr`, `run`, `bethe`), coupled (`sc`, `scthr`), validation (`bsc`, `unit`), degree optimiser (`opt`), two-way noise (`noise=a/b`) |
| `modq_probe.cpp` | the first probe's simulator (see `PROBE_NOTES.md`), used by the `sim*.sh` drivers |
| `runs/run_uniform.sh`, `runs/run_jobs.sh`, `runs/run_opt.sh`, `runs/simirr*.sh`, `runs/simq4.sh`, `runs/simcheck1.sh` | drivers; outputs in `raw/` |

### 1.1 Population dynamics

Messages are LLRs `L = log P(x=0)/P(x=1)`, kept in two populations by the value of the variable
on the edge (planted setting): V0/V1 (variable-to-check) and C0/C1 (check-to-variable), N
samples each. One iteration (flooding schedule, exactly what the probe does):

* check message toward a variable of value `x`: draw the other neighbours of the row (Poisson,
  mean `kbar n / l` for uniform rows), compute the distribution of their sum mod q by an exact
  DP over Bernoulli(p1_j) (q = 2: product of tanh; q = infinity: DP truncated at the observed
  value), and return `log P(S = y) / P(S = y - 1)` with `y = x + (sum of the others' values)`;
* variable message: `L0 + sum of (D - 1)` check messages of the same type, `D` from the edge
  perspective of the degree distribution, `L0 = log((1-p)/p)`.

Success = the expected number of wrong extrinsic decisions per element of B\A falls below 1e-7;
failure = no 1% improvement of the best value in 300 iterations, or 2000 iterations. Thresholds
are bisections in `r`.

### 1.2 Two things that were needed to make it correct (negative results worth recording)

1. **Clipping LLRs at +-40 is wrong for integer counters.** A zero row is an exact proof that
   all its candidates are 0 (LLR = +inf). Clipped to 40 it can be outvoted by legitimate strong
   contradicting evidence, which flips variables to confidently wrong values. Now: clip 300.
2. **Plain two-population DE is unstable for integer / large-q counters.** With the textbook
   recursion (types fixed, neighbours' messages drawn from V0 / V1), the Nishimori symmetry
   `E1[sigma(c)] = E0[sigma(-c)]` (which every exact likelihood message satisfies) is broken by
   finite-population noise and the violation grows geometrically; after ~5 iterations the
   populations collapse into a period-2 orbit (all true variables "0", then all false ones "1").
   The symptom is an apparent threshold of 7.07d for k = 8 that moves with N (N = 3e4: diverges,
   3e5 and 1e6: converges at 7.1 in 5 iterations) [no result file is kept for this artefact]. **Fix (Nishimori projection):** draw a row's
   other neighbours from the mixture p V1 + (1-p) V0 and re-sample each neighbour's value from
   its own message posterior. Every check message is then an exact likelihood ratio for the
   generated observation, the symmetry holds by construction, and in the infinite-population
   limit the recursion is unchanged. After the fix the symmetry test holds to sampling accuracy
   and thresholds move by < 1.5% between N = 3e4 and 2e5.
   *This instability is also the DE counterpart of what the simulation team saw: undamped BP on
   mod-4 / integer counters diverges on finite graphs (finite-graph noise plays the role of
   finite-population noise).* Note the q = 2 path never showed it (symmetric checks).
3. **Poisson thinning** (exact up to 1e-15): neighbours whose message is numerically certain-0
   contribute nothing to a row sum and are not sampled. This cuts the cost and removes most of
   the (check degree)^2 / N finite-population bias for integer counters (row degree ~170).

### 1.3 Validation

[No result file is kept for the first two rows or for the peeling DE figures; the first two can be recomputed with `bash de.sh mode=unit q=0` and the `mode=bsc` command of section 9. The sim column comes from `PROBE_NOTES.md` (`raw/probe*.jsonl`).]

| check | result | reference |
|---|---|---|
| check-node message vs brute force enumeration (q = 0, 2, 3, 4, 8; random inputs, degree <= 10) | max rel. error 2.5e-15 | exact |
| BSC threshold of the (3,6) regular LDPC ensemble (`mode=bsc`, syndrome-source form) | p* in [0.0841, 0.0845] (N = 1e5) | 0.084 (Richardson-Urbanke) |
| q = 2, k = 3 uniform | 12.65 | sim (d = 1K): 13 ok 12/12, 12 fails |
| q = 2, k = 4 uniform | 11.42 | sim: 12 ok, 11.5 10/12, 11 fails |
| q = 2, k = 5 uniform | 11.49 (N = 5e4), 11.52 (N = 2e5) | sim: 12 ok, 11.5 6/12 |
| q = 2, k = 6 uniform | 11.95 | sim: 13 ok, 12 4/12 |
| q = infinity, k = 8 uniform | 4.70 (N = 3e4), 4.73 (5e4), 4.76 (2e5) | peeling DE 7.38 (must be above BP: ok). **Sim: 5.8 at d = 10K; at d = 1K both undamped and damped (0.5) BP fail at 5.0** (raw/simcheck1.jsonl) |

So for q = 2 DE and simulation agree to within the simulation's resolution already at d = 1K.
For integer counters there is a large finite-size gap (section 2.2).

## 2. Uncoupled (uniform) BP thresholds, n/d = 101

`raw/uniform_nd101.jsonl` (q = 2: N = 5e4; others N = 3e4; one seed; bisection tolerance 0.4%
of r). Statistical spread between seeds / N: about +-0.3% for q = 2, about -1.3% bias at N = 3e4
for integer counters (k = 8: 4.70 at N = 3e4, 4.73 at 5e4, 4.76 at 2e5). `raw cost` = r log2 q / LB
(rows sent raw); `entropy cost` = r H(Y mod q) / LB (ideal per-row entropy coder, Y ~ Poisson(k/r)).
`iters` = flooding iterations DE needed at the reported r (just above threshold).

| q | k | BP threshold r = l/d | raw cost / LB | entropy-coded cost / LB | iters |
|---|---|---|---|---|---|
| 2 | 3 | 12.65 | 1.563 | 1.093 | 228 |
| 2 | 4 | **11.42** | **1.411** | 1.149 | 133 |
| 2 | 5 | 11.49 | 1.420 | 1.234 | 177 |
| 2 | 6 | 11.95 | 1.477 | 1.330 | 107 |
| 2 | 7 | 12.61 | 1.559 | 1.434 | 129 |
| 2 | 8 | 13.27 | 1.639 | 1.532 | 347 |
| 2 | 9 | 14.04 | 1.735 | 1.637 | 170 |
| 2 | 10 | 14.71 | 1.818 | 1.730 | 156 |
| 4 | 3 | 7.46 | 1.844 | 1.084 | 394 |
| 4 | 4 | 6.23 | 1.539 | 1.145 | 281 |
| 4 | 5 | **5.97** | **1.475** | 1.223 | 143 |
| 4 | 6 | 6.01 | 1.484 | 1.304 | 244 |
| 4 | 7 | 6.20 | 1.533 | 1.393 | 289 |
| inf | 3 | 7.32 | - | **1.084** | 409 |
| inf | 4 | 5.83 | - | 1.137 | 93 |
| inf | 5 | 5.28 | - | 1.199 | 99 |
| inf | 6 | 4.99 | - | 1.255 | 96 |
| inf | 7 | 4.84 | - | 1.310 | 30 |
| inf | 8 | 4.71 (4.76 at N = 2e5) | - | 1.352 | 207 |
| inf | 9 | 4.66 | - | 1.400 | 43 |
| inf | 10 | 4.62 | - | 1.441 | 269 |
| inf | 11 | 4.59 | - | 1.479 | 205 |
| inf | 12 | 4.58 | - | 1.515 | 312 |

Not run (CPU budget; trend is clear): q = 3, 5, 8 and q = 4 with k >= 8, q = 2 with k = 11, 12.
For q = 2 and q = 4 the uncoupled threshold is minimised at k = 4-5 and rises with k; for integer
counters it keeps falling slowly with k (BP, unlike peeling, gets better with k: peeling DE is
7.23 / 7.02 / 7.38 at k = 4 / 6 / 8; no result file is kept for these).

### 2.1 q = 2: DE agrees with d = 1K simulation

k = 3, 4, 5, 6: DE 12.65 / 11.42 / 11.49 / 11.95 vs the probe's 50%-points ~12.5 / ~11.3 /
~11.5 / ~12.3. The uncoupled binary ensemble has essentially no finite-size gap at d = 1K
(rows have only ~45 neighbours, 4-cycles are rare: expected number of 4-cycles through a column
~ n k^4 / (2 l^2) = 0.24 at k = 5, d = 1K).

### 2.2 Integer counters: a large finite-size gap, and why

DE: 4.76d for k = 8. Simulations: 5.8d at d = 10K (sc_sim BP with damping + decimation); at d = 1K
the probe fails at 5.0 both undamped (diverges, ~30K wrong) and damped 0.5 (~7.7K wrong).
Two reasons, both structural:
* **Dense rows, short cycles.** At r ~ 5 a row has k n / l ~ 160 candidates. The expected number
  of 4-cycles through a column is n k^4 / (2 l^2) ~ 8 at d = 1K and ~0.8 at d = 10K (k = 8,
  r = 5); it decays only like 1/d. The computation tree is not tree-like at depth 2 until d is
  ~1e5. For q = 2 at r ~ 11 this number is 30x smaller.
* **The planted BP trajectory is unstable for integer counters** (section 1.2): perturbations that
  break the Nishimori symmetry grow geometrically. On a finite graph cycles supply such
  perturbations, which is why undamped BP oscillates and damping is needed; damping in turn
  slows the flow. DE converges at 4.76 in ~50-200 iterations only because its populations are
  kept on the symmetric manifold.
Expect the integer uniform-BP threshold to keep dropping from 5.8d toward ~4.8d with d (d =
1e5-1e6). This is a prediction, not checked here.

## 4. Bounds on MAP decoding (exact numerics, asymptotic d -> infinity), n/d = 101

`bounds.cpp`, `raw/bounds.txt` (also n/d = 21). Three quantities per (q, k):

* **counting bound** `r H(Y mod q) >= LB/d`, Y ~ Poisson(k/r). Necessary for any decoder.
* **Renyi-2 / collision bound** `r H_2(Y mod q) >= LB/d` (the lead's PROBE_NOTES heuristic):
  the first moment evaluated at the typical overlap with *Poisson-independent rows*. It is
  **not** a valid bound for k-regular columns: with the ball totals fixed the collision
  probability is smaller, badly so at small k (k = 3, q = 2: 46.0 vs the correct 14.3).
* **first-moment bound over all Hamming distances** (new, rigorous up to ignoring that a
  column's k rows are distinct): `E #{x' != x, |x'| = d, M x' = M x mod q}` =
  `sum_a C(d,a) C(n-d,a) P_a`, with `log P_a = l min_s [log g_q(s) - 2 mu log(s/mu) - 2 mu]`,
  `mu = k a / l`, `g_q(s) = e^{2s} Pr[Skellam(s,s) = 0 mod q]` (saddle point of the
  multinomial with fixed totals). `r_1M` = smallest r with a negative exponent for every
  overlap alpha = a/d in (0,1]. Above r_1M the true x is w.h.p. the unique d-sparse solution
  (MAP succeeds); assumes Bob knows d (q = infinity: free, sum y = k d; finite q: send d).
  The worst overlap at r_1M is alpha* ~ 0.9-0.97 (near-independent x') for k >= 4, but small
  alpha (~0.7) for k = 3, where low-weight structures dominate.

So the MAP threshold lies in [r_count, r_1M]. The two are within 1-5% for k >= 5 except for
integer / large q (10%).

| q | k | r_count | r_1M | Renyi-2 (invalid) | raw cost/LB at r_count | raw cost/LB at r_1M | entropy-coded cost/LB at r_1M |
|---|---|---|---|---|---|---|---|
| 2 | 3 | 10.85 | 14.35 | 46.04 | 1.340 | 1.773 | 1.169 |
| 2 | 4 | 9.35 | 10.74 | 12.57 | 1.156 | 1.327 | 1.103 |
| 2 | 5 | 8.75 | 9.44 | 9.84 | 1.081 | 1.166 | 1.063 |
| 2 | 6 | 8.45 | 8.84 | 8.95 | 1.044 | 1.092 | 1.039 |
| 2 | 8 | 8.21 | 8.34 | 8.35 | 1.015 | 1.030 | 1.014 |
| 2 | 10 | 8.14 | 8.17 | 8.18 | 1.005 | 1.009 | 1.004 |
| 2 | 12 | 8.11 | 8.11 | 8.13 | 1.002 | 1.002 | 1.000 |
| 3 | 3 | 7.03 | 8.19 | 23.95 | 1.377 | 1.604 | 1.082 |
| 3 | 4 | 5.87 | 6.37 | 7.22 | 1.151 | 1.246 | 1.056 |
| 3 | 5 | 5.46 | 5.71 | 5.88 | 1.069 | 1.119 | 1.037 |
| 3 | 6 | 5.28 | 5.42 | 5.46 | 1.034 | 1.061 | 1.024 |
| 3 | 8 | 5.15 | 5.19 | 5.20 | 1.009 | 1.016 | 1.007 |
| 3 | 10 | 5.12 | 5.12 | 5.13 | 1.003 | 1.003 | 1.001 |
| 3 | 12 | 5.11 | 5.11 | 5.11 | 1.001 | 1.000 | 0.999 |
| 4 | 3 | 6.27 | 7.17 | 23.02 | 1.550 | 1.773 | 1.065 |
| 4 | 4 | 4.95 | 5.37 | 6.29 | 1.222 | 1.327 | 1.052 |
| 4 | 5 | 4.46 | 4.72 | 4.92 | 1.103 | 1.166 | 1.042 |
| 4 | 6 | 4.26 | 4.42 | 4.47 | 1.052 | 1.092 | 1.032 |
| 4 | 8 | 4.11 | 4.17 | 4.18 | 1.016 | 1.030 | 1.013 |
| 4 | 10 | 4.07 | 4.08 | 4.09 | 1.005 | 1.009 | 1.004 |
| 4 | 12 | 4.05 | 4.06 | 4.06 | 1.002 | 1.002 | 1.000 |
| 5 | 3 | 6.13 | 7.00 | 22.99 | 1.758 | 2.009 | 1.062 |
| 5 | 4 | 4.65 | 5.10 | 6.11 | 1.335 | 1.464 | 1.053 |
| 5 | 5 | 4.06 | 4.38 | 4.64 | 1.166 | 1.256 | 1.051 |
| 5 | 6 | 3.80 | 4.02 | 4.11 | 1.089 | 1.152 | 1.044 |
| 5 | 8 | 3.59 | 3.70 | 3.71 | 1.031 | 1.061 | 1.026 |
| 5 | 10 | 3.53 | 3.57 | 3.58 | 1.013 | 1.025 | 1.011 |
| 5 | 12 | 3.51 | 3.52 | 3.53 | 1.006 | 1.009 | 1.004 |
| 8 | 3 | 6.11 | 6.98 | 22.99 | 2.263 | 2.586 | 1.061 |
| 8 | 4 | 4.56 | 5.03 | 6.09 | 1.691 | 1.865 | 1.054 |
| 8 | 5 | 3.86 | 4.24 | 4.55 | 1.430 | 1.573 | 1.058 |
| 8 | 6 | 3.47 | 3.81 | 3.94 | 1.284 | 1.412 | 1.063 |
| 8 | 8 | 3.07 | 3.33 | 3.37 | 1.137 | 1.235 | 1.063 |
| 8 | 10 | 2.90 | 3.08 | 3.09 | 1.075 | 1.141 | 1.051 |
| 8 | 12 | 2.82 | 2.93 | 2.94 | 1.044 | 1.087 | 1.036 |
| inf | 3 | 6.11 | 6.98 | 22.99 | - | - | 1.061 |
| inf | 4 | 4.56 | 5.03 | 6.09 | - | - | 1.054 |
| inf | 5 | 3.86 | 4.24 | 4.55 | - | - | 1.058 |
| inf | 6 | 3.45 | 3.81 | 3.94 | - | - | 1.064 |
| inf | 8 | 3.01 | 3.32 | 3.36 | - | - | 1.070 |
| inf | 10 | 2.76 | 3.03 | 3.05 | - | - | 1.072 |
| inf | 12 | 2.59 | 2.84 | 2.85 | - | - | 1.071 |

Observations:
* For **raw mod-q** the best asymptotic potential is at large k: at r_1M the raw cost is
  1.03 (q = 2, k = 8), 1.016 (q = 3, k = 8), 1.03 (q = 4, k = 8), 1.06 (q = 5, k = 8),
  1.24 (q = 8, k = 8) and -> 1.00 as k grows for q <= 5. q = 2 and q = 4 give *identical* raw
  first-moment costs (log P0 for q = 4 at s equals twice log P0 for q = 2 at s/2), q = 3 is
  marginally better (~1%); q >= 8 wastes bits on rows that are rarely >= 8 unless k is large.
* With an ideal entropy coder every q is within ~3-7% of LB at r_1M; integer counters look
  worst at r_1M (1.06-1.07) because their bracket [count, 1M] is the widest. The coupled DE
  (section 3) puts the integer k = 8 MAP threshold near the bottom of the bracket (bulk 3.09
  vs count 3.01), i.e. ~1.04 LB with an ideal coder.
* MAP thresholds for q = 2: k = 4: [9.35, 10.74], k = 5: [8.75, 9.44], k = 6: [8.45, 8.84],
  k = 8: [8.21, 8.34]. So a coupled binary sketch with k >= 6 can in principle reach
  1.04-1.09 LB raw, k = 8 1.02-1.03, before boundary costs.

## 3. Spatially coupled DE

Model (`de.cpp mode=sc/scthr`): the probe's chain, discretised into R row blocks with a window
of w blocks (wfrac = w/R); a column at block s puts its k rows uniformly in blocks s..s+w-1;
row loads follow from the coverage, so boundary rows are lightly loaded exactly as in the probe.
r is the TOTAL rows / d (boundary included). Populations of Nb = 1500 per block and type;
blocks whose error is < 1e-12 are frozen. Discretisation w = 6 (not varied: CPU).
Files: `raw/sc_thr.jsonl`, `raw/sc_runs.jsonl`, `raw/sctest1.txt`.

| q | k | wfrac | coupled BP threshold (total r) | bulk-load r = r (R-w+1)/R | iters at threshold | raw cost/LB | entropy-coded cost/LB | uncoupled DE | MAP bracket [count, 1M] |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 5 | 0.10 | **9.63** (9.59 fails) | 8.82 | 1535 | 1.189 | 1.055 | 11.49 | [8.75, 9.44] |
| inf | 8 | 0.05 | **<= 3.22** (3.20 was the bracket floor; 3.0 fails) | 3.09 | 1894 | - | 1.041 | 4.73 | [3.01, 3.32] |

* **Threshold saturation is clearly there.** In both cases the bulk load at the coupled
  threshold sits inside the MAP bracket, close to the counting bound (q = 2, k = 5: bulk 8.82
  vs [8.75, 9.44]; integer k = 8: bulk 3.09 vs [3.01, 3.32]). So the MAP thresholds of these
  ensembles are close to the counting bound, closer than the first-moment bound suggests.
* **Boundary cost with raw rows** = total/bulk - 1 ~ wfrac: 9% at a 10% window, 4% at 5%.
  With an entropy coder most of it comes back (boundary rows are lightly loaded): q = 2, k = 5:
  raw 1.189 vs entropy-coded 1.055.
* **The wave is slow near threshold**: 1500-1900 flooding iterations in DE at threshold
  (bisection resolution ~0.5%). At r = 10.5 (9% above threshold) q = 2, k = 5 needs 99
  iterations; the front moves ~1 block per 3 iterations at w = 6 (`raw/sctest1.txt`), i.e. the
  wave crosses one window in ~18 iterations there. The count grows roughly like
  1/(distance from threshold). This is why the probe's coupled runs at d = 1K need ~1500
  iterations at 11d and fail at 10.5d with a 1500 cap.
* **The finite-size gap for coupled decoding is large**: q = 2, k = 5, 10% window: DE 9.63,
  probe at d = 1K ~11 (9/12). Integer k = 8, 5% window: DE <= 3.22, sc_sim BP at d = 10K 4.4,
  and the coupled-peeling DE limit is 4.25-4.46 [no result file kept for this range]. At d = 1K a 10% chain has 10 windows of 100
  true elements each, so the front is noisy; integer counters have the dense-row cycle problem
  of section 2.2 on top. **Most of the remaining room for integer counters is finite-size, not
  structural**: asymptotically, coupled integer BP sits at ~1.04 LB with an ideal coder, against
  1.28 measured at d = 10K.
* Not run (CPU budget): window sweeps, q = 4 coupled, k sweeps. Each scthr run cost 15-90 min
  single-threaded; a symmetric-half / sliding-window implementation would cut that 3-5x.

## 5. Irregular column weights (uncoupled), q = 2 and q = 4

Optimiser: `de.cpp mode=opt`, hill climbing on the node-degree fractions over
{2,3,4,5,6,8,12,16,20,30} with common random numbers. Objective at fixed r: converged ?
-10 + iters/400 : log10(final error); N = 1e4, 400-iteration cap; r is lowered 1% whenever the
incumbent converges in < 240 iterations. Degree-2 nodes are constrained by the stability
condition for this channel (BSC(p), Bhattacharyya B = 2 sqrt(p(1-p)), Poisson rows):
`lambda_2 rho'(1) B < 1`, i.e. `f_2 < r / (4 (n/d) sqrt(p(1-p))) ~ r/40` (node fraction).
Files: `raw/opt_q2.jsonl`, `raw/opt_q4.jsonl` (final mixes of the optimiser; its traces
`opt_q2_A.log` and `opt_q4.log` are not kept), `raw/irr_thr.jsonl`, `raw/simirr1.jsonl`,
`raw/simirr2.jsonl`, `raw/simq4.jsonl`. Mix A2 is also in `runs/jobs_irr1.txt`.

### 5.1 q = 2 designs

| design | node-degree mix | kbar | DE threshold (N = 5e4) | raw cost/LB (asymptotic) | sim d = 1K (n = 101K) | sim d = 10K (n = 1.01M) |
|---|---|---|---|---|---|---|
| regular k = 4 (best regular) | 4 | 4 | 11.42 | 1.411 | ~11.3 (50%) | - |
| A1 | 2:0.171, 3:0.091, 5:0.548, 6:0.031, 20:0.032, 30:0.126 | 7.97 | 8.90 (also 8.90 with a 400-iteration cap) | 1.100 | 9.0: 0/6, 9.25: 4/6, 9.5: 6/6, 10: 6/6 | - |
| A2 | 2:0.203, 3:0.127, 5:0.493, 6:0.002, 12:0.005, 20:0.080, 30:0.090 | 7.62 | 8.79 | 1.086 | - | - |
| **A3 (final)** | **2:0.2026, 3:0.1270, 5:0.5135, 8:0.0053, 20:0.0176, 30:0.1340** | 7.77 | ~8.6-8.8 (optimiser incumbent 8.57 at N = 1e4, not converged there) | ~1.07-1.09 | **9.0: 3/8, 9.25: 5/8, 9.5: 7/8** | **9.0: 3/3 (75 iterations)**; 8.8: see section 8 |

What the optimiser found, consistently from the regular start: **most mass on degree 5, a heavy
tail of very high-degree columns (12-15% at degree 20-30), and as many degree-2 and degree-3
columns as stability allows** (f2 ~ 0.20 against the limit ~0.22 at r = 8.6). The high-degree
columns collect evidence from 30 rows, are decided first, and seed the rest (like doping in
LDPC codes). Uncoupled, at d = 10K, A3 decodes at 9.0d = **1.11 LB raw** (+64 hash bits),
against 1.42 for the best regular binary sketch and ~1.37 (probe, d = 1K) for coupled k = 5.
It converges fast (75 iterations at d = 10K) and needs no coupling, no damping and no entropy
coder.

### 5.2 Error floor / residual errors

At d = 1K the failures of A3 near threshold are mostly not stuck decoders but **1-2 residual
wrong bits** (9.25: 5/8 exact, avg wrong 0.5; 9.5: 7/8 exact, avg wrong 0.1), and in every
such run the true set was inside the 0.9 l most likely candidates (`osd90_ok` 8/8). This is
the degree-2 floor: a true and a false degree-2 column hashed to the same row pair are
indistinguishable for any decoder. Expected number per instance ~ f2^2 d (n - d) / C(l, 2)
= 0.04 * 1000 * 100000 / C(9250, 2) ~ 0.09 at d = 1K, r = 9.25; the same formula is
f2^2 (n/d) * 2 / r^2 ~ 0.1 independent of d, so it does not go away at scale (at 10K the
3 trials happened to be clean). Remedies, cheapest first: (i) the 64-bit set hash detects it;
(ii) a Gaussian-elimination / OSD finish on the 0.9 l most likely candidates resolves it here
(osd90_ok 8/8) -- strictly a true/false twin needs one extra bit of side information, so in
practice resolve the few ambiguous twins by the set hash (try both); (iii) lower f2 (e.g.
0.10-0.12) at a small threshold cost.

### 5.3 q = 4 designs

Optimiser chain Q4 (stopped after ~45 accepted moves): from regular k = 5 (5.97) to
**3:0.054, 4:0.015, 5:0.736, 8:0.017, 12:0.033, 20:0.045, 30:0.099** at r = 4.71 (N = 1e4,
400-iteration cap), i.e. **1.165 LB raw** against 1.475 for the best regular q = 4. Same
structure (heavy tail at 20-30); it took up no degree-2 nodes. q = 4 is not better than q = 2
in raw cost (1.165 vs ~1.07-1.09), consistent with section 4 (identical first-moment costs),
and q = 4 needs damping in practice. Simulation: section 8.

## 6. Two-way first message (integer counters, a = b, n/d = 101)

`de.cpp noise=1`: each row also contains Poisson(k a / l) of Alice's unknown elements, which
are subtracted (y = x + S - N); the check message sums over the noise. There is no exact
recovery; we report the DE fixed point: misses (true elements of Bob not recognised) and false
positives, both per element of B\A (`raw/twoway.jsonl`; truth-initialised runs in
`raw/twoway_genie.jsonl`). Capacity point `l (H(Skellam) - H(Poisson)) = L_b`: r_cap = 19.7
(k = 2), 14.0 (k = 3), 12.5 (k = 4), 12.0 (k = 5); the first message then costs 2.2-2.8 L_b.
[These capacity points are computed by hand; no result file or script is kept for them.]

| k | r = 8 | 12 | 16 | 20 | 24 |
|---|---|---|---|---|---|
| 2 | 0.95 / 0.03 | 0.67 / 0.16 | 0.40 / 0.15 | 0.26 / 0.08 | 0.18 / 0.05 |
| 3 | 0.85 / 0.08 | 0.49 / 0.13 | 0.23 / 0.08 | 0.09 / 0.01 | 0.05 / 0.005 |
| 4 | 0.84 / 0.13 | 0.44 / 0.10 | 0.10 / 0.04 | 0.03 / 0.005 | 0.014 / 0.005 |

(miss / false positives per element of B\A; N = 2e4, fp resolution 0.005.)

* The decoded fraction rises smoothly with r; there is no threshold. **Started from the truth
  (genie init), DE converges to the same fixed point** (k = 3 at r = 12/16/20: misses
  0.49/0.21/0.09; k = 4: 0.41/0.11/0.03). The BP fixed point is unique, so there is no BP-MAP
  gap for coupling to close: **coupling cannot help the two-way first message, above or below
  the noisy capacity**; it would only add boundary cost. This is the DE version of sc_study/REPORT.md
  section 6's empirical conclusion.
* Higher k is better at large r (k = 4 beats k = 3 beyond r ~ 14) but costs more entropy per row.
* DE misses are ~2-3x the df_probe numbers (`../../twoway/archive/df/df_probe.cpp`, see `../../twoway/archive/df/DF_NOTES.md`) at the same (k, l/b) (k = 3, r = 16: 0.23 vs 0.083;
  k = 4: 0.10 vs 0.043). The probe adds a greedy clean-up and its own commit rule; DE reports
  raw BP hard decisions. Not reconciled.

## 7. What failed / negative results

* **Bethe (RS) free entropy as a MAP-threshold estimator**: implemented (`mode=bethe`), but with
  N = 3e4 and 1.2e5 samples per term the estimate of H(X|Y)/d for q = 2, k = 5 jumps between
  -1.3 and +0.7 bits/element over r = 8.6-9.6 (`bethe.jsonl`, not kept): the variable term is
  multiplied by n/d = 101 and the three terms cancel. It needs ~100x more samples or a
  variance-reduced (correlated-sample) estimator. Not used; the coupled DE serves as the MAP
  proxy instead.
* Plain two-population DE for integer counters (section 1.2): unstable, gives a fake 7.07d.
* LLR clipping at +-40 for integer counters: wrong (section 1.2).
* The lead's Renyi-2 condition is not a bound for k-regular columns (section 4).
* Uniform integer BP at d = 1K, k = 8, r = 5.0: fails undamped (diverges) and with damping 0.5,
  although DE converges at 4.76 (`raw/simcheck1.jsonl`): finite-size / cycle effect.
* q = 4 irregular design (section 5.3): DE 4.71 (N = 1e4) but at d = 1K damped BP decodes only
  1/6 at 5.25 (`raw/simq4.jsonl`); see section 8 for 5.75.
* Scope not covered (CPU): q = 3, 5, 8 uniform rows of the table; window and k sweeps for the
  coupled DE; q = 4 coupled; coupled + irregular.

## 8. Recommendations for the simulation team

Asymptotically (d -> infinity, n/d = 101), raw rows:

| scheme | rows l/d | raw cost/LB | status |
|---|---|---|---|
| q = 2 regular k = 4, uncoupled | 11.42 | 1.41 | DE = sim |
| q = 2 irregular A3, uncoupled | ~8.7 | ~1.08 | DE (N = 5e4 for A1/A2; A3 from optimiser) |
| q = 2 k = 5, coupled 10% | 9.63 | 1.19 (1.06 entropy-coded) | DE |
| q = 2 k = 8, coupled, small window | ~8.3-8.4 + boundary | ~1.03 + wfrac | bounds + saturation (not run) |
| integer k = 8, coupled 5%, ideal coder | <= 3.22 | 1.04 (entropy) | DE |

What to expect and what to run:

1. **Switch the binary sketch to the irregular mix A3** (`kdist=2:0.2026,3:0.1270,5:0.5135,
   8:0.0053,20:0.0176,30:0.1340`, uniform matrix, plain flooding BP, no damping). Expect
   ~9.0-9.25d at d = 1K (50-60% exact, the rest 1-2 wrong bits) and 9.0d or a bit lower at
   d = 10K (3/3 at 9.0). With the twin fix below that is **1.11-1.14 LB at d = 1K-10K**, better
   than every coupled configuration measured so far (1.37 at d = 1K, 1.56 / 1.28 integer
   coupled at d = 10K with real / ideal coder) and with ~10x fewer iterations.
2. **Handle the degree-2 floor**: on zero-residue failure with a handful of unsatisfied rows,
   enumerate the ambiguous (true, false) degree-2 twins that share both rows and pick the
   combination that matches the 64-bit set hash; or cap f2 at ~0.10-0.12 and re-optimise
   (`bash run_opt.sh` with a modified start; the stability limit is f2 < r/40).
3. **Coupling + irregular** is the obvious next step (not run): the irregular mix already
   decodes within ~6% of the k = 8 MAP region uncoupled, so coupling can only win the last
   ~5% and costs ~wfrac in boundary rows if sent raw. Only worthwhile at large d with a small
   window (<= 5%) and many iterations.
4. **Integer counters**: the DE says coupled BP can reach ~3.2d (1.04 LB with an ideal coder)
   but at d = 10K the measured 4.4d is set by finite-size effects (dense rows, ~1 four-cycle per
   column, slow wave). Expect improvement only with d (or with a decoder that is robust to short
   cycles); do not expect the 3.2d limit at d <= 1e5.
5. q = 4 raw offers nothing over q = 2 in the bounds (identical first-moment raw cost) and is
   worse in practice (damping needed, larger finite-size gap). q = 3 is 1% better than q = 2 in
   the bounds only.
6. Two-way: do not couple the first message (unique BP fixed point).

Latest simulation results (probe, `raw/simq4.jsonl`, `raw/simirr2.jsonl`, `raw/uniform_nd21.jsonl`):

* q = 4 irregular (section 5.3) at d = 1K, damping 0.5: 5.25d 1/6, **5.75d 4/4 (25 iterations)**,
  so ~5.5d = 1.36 LB raw at d = 1K: better than regular q = 4 (fails at 6.0-6.5 damped) but
  worse than binary A3 (~9.25d = 1.14). DE said 4.71 (N = 1e4): the q = 4 finite-size gap is
  ~15%, much larger than for q = 2.
* A3 at d = 10K: **8.8d 0/3** (stuck, ~6.6K wrong), **8.9d 1/3**, 9.0d 3/3. So the d = 10K
  threshold is ~8.9-9.0d (1.10-1.11 LB raw), within ~2-3% of the DE estimate (~8.6-8.8);
  failures just below threshold are stuck decoders, not the degree-2 floor.
* n/d = 21 uniform DE (N = 3e4): q = 2 k = 4: 7.59d (1.31 raw), k = 5: 8.02d (1.38); q = 4
  k = 5: 4.03d (1.39 raw); integer k = 8: 3.06d (1.41 entropy-coded). REPORT section 5.1 measured
  uniform integer BP at 4.2d (n = 105K): the same dense-row finite-size gap as at n/d = 101.
  Counting / first-moment at n/d = 21 are in `raw/bounds.txt` (q = 2 k = 5: [5.95, 6.18]).
  The irregular design was not re-optimised for n/d = 21.

## 9. Reproduce

What is kept:

* Code (this folder): `de.cpp`, `bounds.cpp`, `modq_probe.cpp`.
* Runners (`runs/`): `de.sh`, `run_bounds.sh`, `run_uniform.sh`, `run_jobs.sh` with the job lists `jobs_irr1.txt`, `jobs_tw.txt`, `jobs_tw2.txt`, `run_opt.sh`, `simirr1.sh`, `simirr2.sh`, `simq4.sh`, `simcheck1.sh`, and the first probe's scripts `probe1.sh`, `probe2.sh`, `probe3.sh`, `probe5.sh` (they write `raw/probe{1,2,3,5}.jsonl`).
* Results (`raw/`): `bounds.txt`, `uniform_nd101.jsonl`, `uniform_nd21.jsonl`, `val4.txt`, `sc_thr.jsonl`, `sc_runs.jsonl`, `sctest1.txt`, `opt_q2.jsonl`, `opt_q4.jsonl`, `irr_thr.jsonl`, `simirr1.jsonl`, `simirr2.jsonl`, `simq4.jsonl`, `simcheck1.jsonl`, `twoway.jsonl`, `twoway_genie.jsonl`, and the first probe's `probe{1,2,3,5}.jsonl` (see `PROBE_NOTES.md`). `val4.txt`, `sc_thr.jsonl`, `sc_runs.jsonl` and `sctest1.txt` were run by hand with `de.sh`; each line carries its options.
* Tools (`runs/`): `summarize.sh` (markdown table rows from a thresholds file).

Development runs, logs and duplicates (the optimiser traces and the Bethe estimator output) were removed on 2026-11-23; their outcomes are in the text.

All commands are run from `limit_study/oneway/theory/runs/` in WSL (the scripts find the study folder from
their own location and cd to `runs/` themselves; binaries are built into /tmp/cs/theory, the probe of the `probe*.sh` scripts into /tmp/cs/ow).
Results go to `../raw/`. Single-threaded except where noted; 3 jobs max were used.

```bash
cd <limit_study>/oneway/theory/runs
bash run_bounds.sh                                 # ../raw/bounds.txt (~20 s)
bash de.sh mode=unit q=0                           # check-node unit test
bash de.sh mode=bsc q=2 k=3 rdeg=6 lo=0.07 hi=0.10 tol=0.0005 N=100000   # (3,6) BSC: 0.084
bash run_uniform.sh ../raw/uniform_nd101.jsonl 50000 101 "2" "3 4 5 6 7 8 9 10" 1
bash run_uniform.sh ../raw/uniform_nd101.jsonl 30000 101 "0 4" "3 4 5 6 7 8 9 10 11 12" 1
bash de.sh mode=scthr q=2 k=5 wfrac=0.1 w=6 Nb=1500 lo=9.0 hi=11.5 tol=0.05 iters=3000 stall=300
bash de.sh mode=scthr q=0 k=8 wfrac=0.05 w=6 Nb=1500 lo=3.0 hi=4.75 tol=0.03 iters=3000 stall=300
bash de.sh mode=sc q=2 k=5 r=10.5 wfrac=0.1 w=8 Nb=2000 iters=1500 verbose=1   # wave trace
bash run_opt.sh A 300                              # q = 2 optimiser (../raw/opt_q2.jsonl; trace .log)
bash run_opt.sh Q4 200                             # q = 4 optimiser (../raw/opt_q4.jsonl)
bash run_jobs.sh jobs_irr1.txt ../raw/irr_thr.jsonl 1    # DE thresholds of A1/A2
bash simirr1.sh; bash simirr2.sh; bash simq4.sh          # probe simulations of the designs
bash simcheck1.sh                                        # integer uniform BP at d = 1K
bash probe1.sh; bash probe2.sh; bash probe3.sh; bash probe5.sh   # the first probe's scans (../raw/probe*.jsonl)
bash run_jobs.sh jobs_tw.txt ../raw/twoway.jsonl 1       # two-way DE
bash run_jobs.sh jobs_tw2.txt ../raw/twoway_genie.jsonl 1  # two-way DE, genie start
bash summarize.sh ../raw/uniform_nd101.jsonl       # markdown table rows
```
(From Windows: `MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu -- bash <limit_study>/oneway/theory/runs/<script> 2>&1 | tr -d '\0'`.)
The number of optimiser evaluations is the second argument of `run_opt.sh` (the script sets
`OPT_EVALS` from it). The probe of `PROBE_NOTES.md` is built from `modq_probe.cpp` in this folder.

Exactness legend: bounds = deterministic numerics (asymptotic, distinct-rows effect ignored);
DE thresholds = sampled (population N stated; seed-to-seed ~+-0.3% for q = 2, -1.3% N-bias
for integer at N = 3e4); coupled thresholds = sampled, w = 6 discretisation, 1 seed;
optimiser outputs = noisy (N = 1e4, CRN) and must be re-thresholded (done for A1, A2);
simulations = probe, trial counts stated.
