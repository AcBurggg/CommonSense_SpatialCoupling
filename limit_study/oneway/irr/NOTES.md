# One-way SetX with a one-bit sketch and irregular column weights

*Layout (2026-11-23): code and notes are in this folder (`oneway/irr/`), scripts and result files in `runs/` (guide: `runs/INDEX.md`). Commands are run from inside `runs/`, with the tools of this folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

Directory: `limit_study/oneway/irr/`. Simulator `osim.cpp`, design tool `de_lp.py`.
All numbers are simulator-level (no rANS/BCH layer is needed: the sketch is sent raw, one bit per row).

## The scheme

Setting of the paper's one-way experiment: A ⊆ B, |B| = n, d = |B \ A| = |B| − |A| (known exactly).

* Alice sends `M·1_A mod 2` (l bits), |A| (32 bits) and a 64-bit hash of A. Cost = l + 96 bits.
* Element j picks `k_j` rows by hashing; `k_j` is drawn (by hash) from a fixed mix `kdist`. No coupling,
  no windows: rows are uniform over the whole sketch.
* Bob computes `y = M·1_B − M·1_A mod 2 = M·x mod 2`, x = indicator of B \ A, and runs plain
  sum-product BP. This is syndrome decoding of a d-sparse source, i.e. a binary LDPC code over a
  BSC(d/n) with all-zero codeword, with Poisson row degrees.
* Cheap additions on Bob's side make it reliable (none costs a bit):
  1. **Hash-guided finish.** BP sometimes stops with 2-6 unsatisfied rows (two weight-2 columns with the
     same row pair cannot be told apart by any decoder; about 5 such pairs exist at any scale). A bounded
     search over flips of low-|LLR| elements lists the completions with weight exactly d (list size <= 2-4);
     the 64-bit hash picks.
  2. **Codeword repair.** Rarely BP converges with every row satisfied but a wrong set: it locked onto the
     wrong member of a 3-cycle of light columns (seen once in 60 paper-scale trials). Bob sees it because
     the weight is not d (or the hash fails). All codewords of weight 2-3 that contain a decided-1 element
     are enumerated (pivot on the element's smallest row, look the third column up in a hash map); the hash
     picks. Added on 2026-11-17 (`finish(true)` in `osim.cpp`).
  3. **Elimination finish** (`ge=1`): information-set decoding on the uncertain elements, see below.
  4. **Rateless top-up** (optional, costs a second message): Alice appends rows that continue the same
     ensemble (an element of base weight k joins a new block with probability k·add/l0).

## Design of the weight mix

`de_lp.py` is an exact (quantised) density evolution for this ensemble plus the classic LP design step
(maximise Σλ_i/i subject to error contraction along the recorded DE trajectory, the stability condition
λ2·c·2√(p(1−p)) ≤ 0.98 and a trust region). Notes on the DE: check update in the sign/log-tanh domain as a
compound Poisson (FFT), saturating convolutions for the variable update, and a projection onto symmetric
densities after every step (without it, round-off mass at −LMAX is amplified by λ2·c per iteration).

    python ../de_lp.py thr "<mix>" [nd=101]
    python ../de_lp.py opt "<degree list>" start="<mix>" [nd=101] [iters=40] [trust=0.03] [mu=0.002] [r=<start rows/elem>]

Thresholds (rows per unique element, n/d = 101; the limit is 8.094):

| mix | max weight | DE threshold | /limit |
|---|---|---|---|
| regular k=4 | 4 | 11.43 | 1.412 |
| A `2:0.171,3:0.091,5:0.548,6:0.031,20:0.032,30:0.126` | 30 | 8.98 | 1.109 |
| B `2:0.203,3:0.127,5:0.493,6:0.002,12:0.005,20:0.080,30:0.090` | 30 | 8.83 | 1.091 |
| C `2:0.2110,3:0.2024,4:0.0002,5:0.3522,6:0.0313,8:0.0296,12:0.0246,16:0.0056,20:0.0481,30:0.0951` | 30 | 8.61 | 1.064 |
| D `2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008` | 100 | 8.54 | 1.055 |
| E `2:0.2076,3:0.2746,5:0.2001,6:0.0787,8:0.0576,12:0.0431,16:0.0231,20:0.0518,30:0.0529,50:0.0092,100:0.0014` | 100 | 8.48 | 1.047 |
| F `2:0.2082,3:0.2929,4:0.0191,5:0.1475,6:0.0771,8:0.0728,12:0.0603,16:0.0387,20:0.0207,30:0.0511,50:0.0116` | 50 | 8.50 | 1.050 |

(Mixes A and B came from sampled DE / hill climbing; sampled DE with 10^4-5·10^4 samples is 1-2 % optimistic.
The counting bound for average weight ≈ 7.3 is ≈ 8.26, so BP is within 3 % of what this ensemble can do.
Mixes from the repaired LP are in the last section.)

(Design log not kept: mix C continued with weights up to 30 only, `2:0.2094,3:0.2392,5:0.2818,6:0.0505,8:0.0439,12:0.0341,16:0.0095,20:0.0367,30:0.0949`, reached 1.057; not simulated. Heavier weights (mixes D, E) were needed to go lower. The LP logs of mixes C to F are not kept either; their mixes and thresholds are the table above.)

## Results

Paper scale, n = 1,010,000, d = 10,000, 12 trials per line, `iters=800 giveup=150` (the seed-51 lines:
`iters=600 giveup=100`), limit = 10.1 KB.
"cost" = (l + 96 + top-up rows) / log2 C(n, d).

| mix | rows/elem | seed | exact | BP alone | finish | top-ups | BP iters | cost / limit |
|---|---|---|---|---|---|---|---|---|
| A | 9.00 | 51 | 9/12 | 5 | 0 | 15 | 270 | 1.141 |
| B | 9.00 | 51 | 12/12 | 9 | 3 | 0 | 86 | 1.113 |
| B | 8.85 | 51 | 7/12 | 3 | 1 | 18 | 304 | (1.128) |
| C | 8.90 | 52 | 12/12 | 10 | 1 | 1 | 80 | 1.103 |
| D | 8.90 | 52 | 12/12 | 11 | 1 | 0 | 75 | 1.101 |
| C | 8.80 | 52 | 12/12 | 9 | 1 | 2 | 129 | 1.092 |
| D | 8.80 | 52 | 12/12 | 10 | 2 | 0 | 99 | 1.089 |
| D | 8.80 | 53 | 11/12 (12/12 with codeword repair) | 6 | 5 | 0 (3 in the stored 11/12 run) | 137 | 1.089 (1.094 in the stored run, with its top-ups) |
| E | 8.75 | 53 | 12/12 | 12 | 0 | 0 | 84 | 1.082 |
| F | 8.75 | 53 | 12/12 | 11 | 1 | 0 | 109 | 1.082 |
| E | 8.70 | 53 | 12/12 | 11 | 1 | 0 | 106 | 1.076 |
| E | 8.65 | 53 | 12/12 | 12 | 0 | 0 | 113 | **1.070** |

(batch 4, seed 54, mix E at 8.65 / 8.60 / 8.55: next section.)

(Result files: seed 51 is `p1.jsonl` (script `p1run.sh`, which calls the runner `p1.sh`), seed 52 is `p2.jsonl`
(`p2run.sh`), seed 53 is `p3.jsonl` (`p3run.sh`). Batch 4, seed 54, is `p4.jsonl`, written by `p4run.sh`, which
runs the same setting and can be given another seed and ratio. The line "12/12 with codeword repair" came from a
single-trial re-run whose script is not kept. `p1run.sh` also lists two lines, A at 8.9 and B at 8.7, that were
not run: `p1.jsonl` has the three lines of the table.)

For comparison at the same scale: CommonSense as published is 2.31× in this study's cost model (22.9 KB
against 10.1 KB in the paper's Example 3), the best spatially coupled counting sketch of this study 1.56×, the best coupled one-bit sketch 1.24× (`../archive/binary`),
mod-4 coupled 1.21× (`../archive/modq`).

Small scale, n = 101,000, d = 1,000, 48 trials (`s1.jsonl`, seed in `s1.sh`), before the elimination finish:

| mix | rows/elem | exact | BP alone | finish | cost / limit |
|---|---|---|---|---|---|
| A | 9.75 | 48/48 | 44 | 4 | 1.217 |
| B | 9.75 | 48/48 | 45 | 3 | 1.217 |
| A | 9.50 | 48/48 | 45 | 3 | 1.187 |
| B | 9.50 | 48/48 | 42 | 5 (+1 top-up) | 1.187 |

## Batch 4 and the elimination finish (2026-11-17)

Paper scale, mix E, seed 54 (`p4.jsonl`), 12 trials per line:

| rows/elem | exact | BP alone | finish | top-ups | cost / limit |
|---|---|---|---|---|---|
| 8.65 | 12/12 | 10 | 2 | 0 | **1.070** (24/24 together with seed 53, `p3.jsonl`) |
| 8.60 | 12/12 | 8 | 4 | 1 (1 % more rows, second message) | 1.064 base, 1.065 with the top-up |
| 8.55 | 11/12 | 6 | 2 | 9 | (threshold stalls: this is the finite-size edge of mix E) |

**Elimination finish** (`ge=1`, `ge_finish()` in `osim.cpp`). At d = 1000 the failures between 9.0 and 9.5
rows per element are not threshold stalls but small leftovers: BP ends with 2-40 unsatisfied rows and a
few dozen wrong elements. Additions, all on Bob's side:

1. *Information-set decoding on a candidate set.* U = elements with |LLR| < T plus the light columns
   (weight ≤ 3) within one or two steps of an unsatisfied row. Gaussian elimination of "every row
   satisfied" over U; the candidates are the base solution and the solutions with 1, 2 (≤ 1200 free
   columns) or 3 (≤ 128 free columns) free columns flipped; weight d and the 64-bit hash pick. The first
   information set is "least reliable columns first" (classic BP + OSD); BP can be *confidently* wrong
   inside a trapping set, so 15 more sets use random column orders (Lee-Brickell). T is raised through
   5, 8, …, 24 while U stays below 6000 elements.
2. *Two-stage repair* (`finish2()`). First the few flips that satisfy every row whatever the weight, then
   the light codeword that restores weight d (BP had picked the wrong member of a short cycle somewhere
   else).
3. The hash-guided finish and the codeword repair run first; the elimination only sees what they leave.

In the simulation the list membership of the true solution is computed instead of hashing every
candidate; the list sizes are recorded (`max_list`), at most ≈ 10^6 candidates.

Tried on the way and dropped: plain elimination with ≤ 12 free variables (the uncertain set is too
large for a unique solution), weight descent / simulated annealing in the solution space, BP restarts
with everything outside U pinned, basis shortening (the null vectors are heavy, median weight 21).

Small scale, n = 101,000, d = 1,000, 48 trials per cell, seeds 61 and 62 (`s4.jsonl`, `s4b.jsonl`):

| rows/elem | cost / limit | mix D | mix E | before (finish + repair only) |
|---|---|---|---|---|
| 9.25 | **1.156** | 48/48, 48/48 | 48/48, 48/48 | D 47/48, E 46/48 |
| 9.00 | 1.125 | 46/48, 44/48 | 47/48, 46/48 | |
| 8.75 | 1.094 | 27/48 | 31/48 | |
| 8.50 | 1.063 | 0/48 | 0/48 | |

(The "before" column is `s2.jsonl`, seed 61, written by `s2.sh`. `s3.jsonl` (`s3.sh`) has the same trials
with a guess-and-restart step. `s4.sh` runs the same setting with the current finish.)

So the single-message cost at d = 1000 drops from 1.187× (9.5 rows, the lowest fully reliable point
before) to **1.156×** (192/192). What is left below 9.25 are threshold stalls (hundreds of unsatisfied
rows) and, rarely, a mid-size trapping set (30 unsatisfied rows, 50 wrong elements) that 16 information
sets do not crack.

Patience check (mix E, n = 101,000, d = 1,000, seed 61, 48 trials, giveup=800 iters=4000): 47/48 at 9.0 and
33/48 at 8.75 rows per element, against 47/48 and 31/48 with the default patience (`s4.jsonl`). More BP
iterations do not move the small-scale working point. (Its script and result file are not kept; this
paragraph is the record.)

## Other difference rates

The mix has to be designed for the rate n/d (the stability bound on the weight-2 share moves).

n/d = 21 (limit 5.80 bits per unique element), mix G
`2:0.3428,3:0.2505,5:0.1609,6:0.0706,8:0.0672,12:0.0143,16:0.0185,20:0.0481,30:0.0171,50:0.0098,100:0.0003`
(DE threshold 6.27 = 1.081×; LP log not kept, the mix is also in `g1.sh` and `g2.sh`; runs `g1.jsonl`, `g2.jsonl`):

| n | d | rows/elem | exact | cost / limit |
|---|---|---|---|---|
| 210,000 | 10,000 | 6.40 | 12/12 | 1.105 |
| 210,000 | 10,000 | 6.36 / 6.33 / 6.30 | 24/24 each | 1.098 / 1.093 / **1.088** |
| 21,000 | 1,000 | 6.80 | 96/96 | 1.190 |
| 21,000 | 1,000 | 6.70 | 48/48 + 95/96 | 1.173 |
| 21,000 | 1,000 | 6.60 / 6.50 | 93/96, 95/96 | 1.156 / 1.139 |

For comparison, §5.1 of `../../../sc_study/REPORT.md` (the first study) has 1.91× for the coupled counting sketch at this rate.

## The design tool was repaired; what that changes (2026-11-17, late)

Two defects of `de_lp.py` (and of its two-way sibling `../../twoway/fpdf/de_mix.py`) showed up when the
design for n/d = 1001 refused to move:

1. **The LP step had no lower bounds.** `x ≥ max(x0 − trust, 0)` was missing, so the LP could push a
   fraction below zero; the clipped and renormalised result was often worse than the start. Mixes C-G
   were found in spite of it. Fixed (plus row scaling in the simplex, and options `stab=` for the
   stability margin and `cap=<weight>:<max edge fraction>`).
2. **The row density is never optimised.** The LP works at a fixed mean row degree c = k̄/(r·p), which the
   starting point sets. For n/d = 101 and 21 the threshold is flat in c; for sparse differences it is not.
   Still manual: start from a heavier or lighter mix (`r=` sets the starting rows per element).

DE thresholds after the repair (k̄/r = c·p is the share of an element's weight per row-per-element):

| n/d | mix | k̄/r | DE threshold / limit |
|---|---|---|---|
| 101 | E (before) | 0.86 | 1.047 |
| 101 | N1 `2:0.2054,3:0.3548,6:0.1272,8:0.1703,12:0.0087,16:0.0558,30:0.0657,50:0.0121` | 0.86 | 1.036 |
| 101 | N2 `2:0.2049,3:0.3544,6:0.1143,8:0.1867,16:0.0585,30:0.0607,50:0.0205` | 0.89 | 1.033 |
| 101 | starts with k̄/r = 0.82, 0.76 (stopped early) | | 1.040, 1.050 |
| 101 | R1, weight-3 share capped at mix E's: `2:0.2029,3:0.2728,4:0.1721,8:0.1756,12:0.0925,30:0.0758,50:0.0083` | 0.85 | 1.039 |
| 21 | G (before) / re-run from another start | 0.90 / 0.70 | 1.081 / 1.081 |
| 1001 | `2:0.1001,3:0.3348,6:0.3130,8:0.0495,12:0.0720,16:0.1307` | 0.50 | 1.132 |
| 1001 | H `2:0.0923,3:0.3130,6:0.2552,8:0.1027,12:0.0429,16:0.0994,30:0.0635,50:0.0311` | 0.76 | **1.044** |

(The LP logs of these runs are not kept; the mixes and values in this table are their record. The mixes are
also in the scripts that simulate them: N1 in `n1.sh`, R1 in `r1.sh`, H and O in `g3.sh` to `g6.sh`. No
result file is kept for the two early-stopped starts, 1.040 and 1.050.)

**At n/d = 101 the better thresholds do not carry over at these sizes.**

Paper scale (n = 1,010,000, d = 10,000, 12 trials, seed 54, `n1p.jsonl`), mix N1:

| rows/elem | exact | single message | top-ups | cost / limit (base, average incl. top-ups) |
|---|---|---|---|---|
| 8.55 | 11/12 | 10 | 4 | 1.058, 1.061 |
| 8.50 | 12/12 | 11 | 2 | 1.052, **1.053** |
| 8.45 | 12/12 | 6 | 11 | 1.045, 1.055 |

Mix E at 8.65 is 24/24 without a single top-up (1.070); N1 at 8.55 is not. So the single-message number
stays **1.070×**; if a 1 % top-up in a second message is accepted when the hash fails (1 to 2 runs in
12), N1 at 8.50 rows gives **1.053×** on average.

Small scale (n = 101,000, d = 1,000, 96 trials, seed 61; `n1s.jsonl`, `r1s.jsonl`):

| rows/elem | N1 | R1 | D and E (2 × 48, from the table above) |
|---|---|---|---|
| 9.25 | 93/96 | 94/96 | 96/96 and 96/96 |
| 9.00 | 89/96 | 93/96 | 90/96 and 93/96 |
| 8.75 | 59/96 | 60/96 | 27/48 and 31/48 |

The failures of N1 at 9.25 are mid-size stuck states (25-110 wrong elements), i.e. the lower threshold
is bought with a wider waterfall. Mixes D and E stay the choice at d = 1000.

**At n/d = 1001 undamped BP often does not start; damping fixes that (added 2026-11-18).** Mix H and the earlier mix for this rate
(O = `2:0.1001,3:0.3348,6:0.3130,8:0.0495,12:0.0720,16:0.1307`), `g3.jsonl`, `g3_giveup150.jsonl`,
`g4.jsonl`:

| n | d | mix | rows/elem | cost / limit | exact |
|---|---|---|---|---|---|
| 1,001,000 | 1,000 | H | 13.6 | 1.201 | 20/48 (`giveup=150`), 10/24 (`giveup=1000 iters=3000`) |
| 1,001,000 | 1,000 | H | 14.6 | 1.289 | 24/24 |
| 1,001,000 | 1,000 | H | 15.6 | 1.377 | 24/24 |
| 1,001,000 | 1,000 | O | 14.6 | 1.289 | 23/24 |
| 1,001,000 | 1,000 | O | 15.6 | 1.377 | 24/24 |
| 4,004,000 | 4,000 | H | 13.0 | 1.142 | 1/6 |

The table above is without damping. Its failures are complete stalls, and more patience does not change
the rate (42 % with `giveup=150` and with `giveup=1000`). An earlier version of this note put that down
to a small-number start-up event (the ≈ 95 unique elements of weight 30 or 50). That was wrong. It is an
oscillation of undamped flooding BP: a row holds ≈ 660 elements here, in one iteration many unflipped
elements switch on together, and the next iteration switches all of them off again (per-iteration trace
of the same effect in the two-way runs: `../../twoway/fpdf/NOTES.md`, "Ethereum shape", finding 1).
With `damp=0.5` (damping of the check-to-variable messages; the option existed and had never been used
at this rate), mix H, `g5.jsonl` (seed 83) and `g6.jsonl` (seed 85, the seeds of the undamped d = 4000
line):

| n | d | rows/elem | cost / limit | exact, undamped | exact, damp = 0.5 | iterations |
|---|---|---|---|---|---|---|
| 1,001,000 | 1,000 | 13.6 | 1.201 | 10/24, 20/48 | **24/24** | 73 |
| | | 12.9 | 1.140 | | 19/24 | 247 |
| | | 12.4 | 1.096 | | 10/24 | 389 |
| 4,004,000 | 4,000 | 13.0 | 1.142 | 1/6 | **6/6** | 83 |
| | | 12.4 | 1.089 | | **6/6** | 164 |

So the single-message working point for sparse differences is 1.20× at d = 1000 (1.29× before) and
1.09× at d = 4000 (6 of 6; undamped 1 of 6 even at 1.14×), against mix H's threshold of 1.044. What is left is an
ordinary finite-size waterfall, which narrows with d. Larger d and a mix without weight-2 columns
(which mattered in the two-way runs at this sparsity) were not run. At n/d = 101 and 21 a row holds about
90 and 20 elements and damping was not needed; it was not re-tested there one-way (two-way at that density:
no change, `../../twoway/fpdf/runs/h1.jsonl`).

## Why irregular and uncoupled beats coupled here

* Spatial coupling reaches the same asymptotic threshold, but its decoding wave stalls on local density
  fluctuations (a 5 % window at d = 10K holds ~500 unknowns, ±4.5 %), so it needs ~10-15 % extra rows at this
  size and 3-10× more iterations. The irregular uncoupled sketch has no wave; its finite-size loss at
  d = 10K is ≈ 2 % over its DE threshold.
* The one-bit sketch needs no entropy coder (rows are balanced bits) and no BCH parity patch.

## Caveats

* Simulator-level: the real `two_party` code path was not rebuilt (needs g++-14; Docker/sudo unavailable).
* d must be known exactly for the weight check; in the one-way setting d = |B| − |A| is exact.
* The mixes are designed for one rate n/d. Other rates need a re-run of `de_lp.py opt ... nd=<n/d>`
  (the stability bound on the weight-2 share tightens as n/d grows).
* 12 trials per paper-scale line: the 12/12 lines bound the failure rate only to roughly < 20 %. With the
  top-up as the fallback a failure costs a second message, not correctness (the 64-bit hash detects it).

## Files

- Code (this folder): `osim.cpp` (simulator), `de_lp.py` (design tool).
- Runners (`runs/`): `bin.sh` (builds the simulator), `build.sh` (older build into /tmp, used by `s1.sh`,
  `p1.sh` and `p3run.sh`), `q.sh` (generic runner), `p1.sh` (paper-scale runner, called by `p1run.sh`).
- Scripts and results (`runs/`): `p1run.sh` + `p1.jsonl`, `p2run.sh` + `p2.jsonl`, `p3run.sh` + `p3.jsonl`
  (paper scale, seeds 51, 52, 53); `p4run.sh` + `p4.jsonl` (paper scale, batch 4); `s1.sh` + `s1.jsonl`,
  `s2.sh` + `s2.jsonl`, `s3.sh` + `s3.jsonl` (seed 61, before the elimination finish),
  `s4.sh` + `s4.jsonl`, `s4b.jsonl` (small scale); `g1.sh` + `g1.jsonl`, `g2.sh` + `g2.jsonl` (n/d = 21);
  `n1.sh` + `n1s.jsonl`, `n1p.jsonl` (mix N1); `r1.sh` + `r1s.jsonl` (mix R1); `g3.sh` + `g3.jsonl`,
  `g3_giveup150.jsonl`, `g4.sh` + `g4.jsonl` (n/d = 1001); `g5.sh` + `g5.jsonl`, `g6.sh` + `g6.jsonl`
  (the same with damping).
- Tools (this folder): `summ.py` (prints a jsonl file as a table: `python ../summ.py <file>.jsonl`).

Development runs, LP logs and duplicates were removed on 2026-11-23; their outcomes are in the text above.
