# Raw mod-q counters + modulus-aware BP (one-way SetX, A ⊆ B)

*Layout (2026-11-23): code (`msim.cpp`) and this note are in this folder; scripts and result files are in `runs/`, and commands are run from inside `runs/` (tools of the folder, if any, as `python ../<tool>.py`). Development runs and logs were removed after a review, so a file marked not kept below is not in the folder; its outcome is in the text.*

Alice sends every counter of `M·1_A` modulo a small `q`, raw (`log2 q` bits each, no entropy
coder, no BCH patch), plus a 64-bit set hash. Bob computes `y_j mod q_j` and decodes the
d-sparse `x = 1_{B\A}` with a BP decoder that knows the modulus. Cost = `Σ_j log2 q_j + 64`
bits. LB = `log2 C(n, d)` = 8,087 bits (small scale) / 80,929 bits (paper scale), i.e.
8.09 bits per element of `B \ A`.

## Summary

| scale | q | k | matrix | l/d | bits/elem | cost/LB | seed 777 | runtime / decode |
|---|---|---|---|---|---|---|---|---|
| paper (n=1.01M, d=10K) | 4 (2/3 at the edges) | 8 | coupled, w=5% | **5.0** | **9.83** | **1.214** | **8/8** (also 8/8 on tuning seed 2) | 165 s avg, 202 s max |
| paper | 4 | 8 | coupled, w=5% | 4.8 | 9.61 | 1.187 | 5/8 (3/3 on seed 1) | 170 s |
| small (n=101K, d=1K) | 4 (2/3 at the edges) | 8 | coupled, w=10% | **5.8** | **11.20** | **1.386** | **16/16** | 7.7 s avg |
| small | 4 | 8 | coupled, w=10% | 5.6 | 10.84 | 1.340 | 14/16 | 9.2 s |
| small | 3 | 8 | coupled, w=10% | 7.2 | 11.48 | 1.419 | 16/16 | 5.4 s |
| small | 2 | 8 | coupled, w=10% | 12 | 12.06 | 1.492 | 16/16 (11.5: 15/16) | 4.3 s |

"2/3 at the edges" = `qclasses=0.4:2,0.9:3`. Rows whose expected load is λ_j < 0.4 are sent
mod 2, rows with λ_j < 0.9 mod 3, the rest mod 4. This covers 2.7K of 50K rows at paper scale.

* **Paper scale: 1.214× LB, confirmed 8/8 on a fresh seed.** For comparison, at paper scale
  integer counters with coupled BP cost 1.28× (ideal entropy coder) or 1.56× (CommonSense
  coder), and the published scheme costs 2.31×. Raw mod 4 beats an *ideal* entropy coder
  on integer counters, and needs no entropy coder and no BCH patch. **The 1.15× target was
  not met.** The 1.15–1.19× points (4.6–4.9d) decode only 0–5 of 8 trials.
* **Small scale: 1.386× (16/16). The 1.30× target was not met.** Small scale is dominated
  by finite-size stalls of the decoding wave (§3). Integer counters + coupled BP at small scale
  are 1.38× with an ideal coder, so mod-q only matches them here.
* The best modulus is q = 4 at both scales. q = 2 and q = 3 come close (paper scale, seed 1:
  q=2 needs 9.5d+ for 1.175×, q=3 needs 6.0d+ for 1.176×, both still failing some trials there).
  q ≥ 5 is clearly worse.
* **Silent errors: 0** in all logged trials (zero mod-q residual with a wrong set never happened,
  with or without the #ones = d stopping check).

## 1. Code: `msim.cpp` (copy of `sc_study/sc_sim.cpp` + `modq=q`)

* `modq=0`: the original code path is untouched, and the binary prints byte-identical JSON to
  `sc_sim` (`regress.sh`, not kept). That script ran both binaries, built with the same flags, on 6
  configurations and compares the JSON with `avg_secs` removed. The configurations are coupled
  BP ×3 (different seeds, windows and k), uniform BP, uniform peeling and uniform MP. All six
  are `SAME` (`regress.txt`, not kept). The mod-q code lives in separate functions and only adds Params
  fields. There is one extra JSON object, printed only when `modq>0`.
* `modq=q > 0`: Bob only sees `ym_j = y_j mod q_j`. Decoder `run_bp_modq`:
  * **Exact peeling stays exact.** Take a row with `u` undecided candidates and residual class
    `r = (ym_j − #known ones) mod q_j`. The true residual is `S ∈ {r, r+q, …}` with `0 ≤ S ≤ u`.
    If `r + q_j > u`, then `S = r` is pinned and the usual rules apply (`S = 0` → all zero,
    `S = u` → all one). Rows with `u < q_j` behave exactly like integer counters. The rule is a
    logical deduction, so it never errs. In practice it fires only in the near-empty first and
    last rows of the chain (36 elements at small scale, 150–200 at paper scale), so the bulk is
    decoded by BP. The "only where aliasing is negligible" variant is subsumed by BP.
  * **Check messages use the exact alias sum.** `P(S_{−t} ≡ r − x_t (mod q_j))` comes from a
    cyclic Poisson-binomial prefix/suffix DP over `Z_{q_j}`. It costs O(deg·q) per row, is
    templated on q, and needs no truncation.
  * The variable update, damping 0.5 and prior `π = d/n` are as in `sc_sim`.
  * Stopping: every row is satisfied mod `q_j` **and**, with `dcheck=1`, `#ones == d`. Success
    means the decoded set equals the truth. A stop with a wrong set counts as a silent error,
    which the hash would reject.
  * **Segmented "freeze" schedule** (`dec_sure=25 warm=1 bp_iters=40 bp_rounds=300–400`). After
    each 40-iteration segment, every variable with `|LLR| > 25` is fixed and removed from the
    graph. The other variables keep their messages. Exact peeling is then re-run, and BP
    continues on the smaller graph. This gives the sliding-window effect for free (item 5): the
    graph shrinks to the undecided wave-front region. Decoding stops after 3 consecutive segments
    that each freeze fewer than 0.2% of the unknowns (`patience=3`). Optionally it decimates
    instead (`dec_frac>0`). The truth was used only for diagnostics: frozen variables were
    **never wrong** (`diag1.log`, not kept; see §3).
  * `lazy=1`: a check row is recomputed only if one of its inputs moved by more than 1e-4. This
    roughly halves the check work.
  * Denormal floats: confident variables pushed `q2c` into the float denormal range, which made
    BP about 4× slower. Clamping `q2c ≥ 1e-30` fixed it [no timing file is kept for this].
* `qclasses=λ1:q1,λ2:q2,…` sets per-row moduli. A row whose *expected* load `λ_j = d·mass_j`
  is below `λ_i` uses `q_i`. The load depends only on the row index, so both sides know it.
* `dest=1`: Bob estimates `d` by maximum likelihood from the `ym_j` histogram, using a
  geometric grid and then a golden-section search over `d'`. He then decodes with `dcheck=0`.
* Extra JSON fields when `modq>0`:
  * `raw_bits` (= `Σ log2 q_j + 64`), `bits_per_elem` and `raw_over_lb`;
  * `entq_over_lb`, the cost if the mod-q symbols were entropy coded instead of sent raw;
  * `entropy_over_lb` and `cs_global_over_lb`, sc_sim's integer-counter cost models at the same
    l, for comparison;
  * `qhist`, `fail_trials`, `max_secs` and `max_d_relerr`.

## 2. Small scale (n = 101,000, d = 1,000)

Screen: `screen2.jsonl` (not kept; every point is in this table), freeze decoder, seed 1, 6 trials per point, k = 8, w = 10% unless
noted. Bits per element = `(l/d)·log2 q + 0.064`.

| q | matrix | smallest l/d with 6/6 (cost/LB) | nearest below |
|---|---|---|---|
| 2 | coupled 10% | 11.5 (1.43) | 11.0: 4/6, 10.5: 1/6 |
| 3 | coupled 10% | 7.2 (1.42) | 7.0: 3/6, 6.8: 4/6, 6.6: 0/6 |
| **4** | coupled 10% | **5.6 (1.39)** | 5.4: 1/6, 5.2: 1/6, 5.0: 0/6 |
| 5 | coupled 10% | 5.2 (1.50) | 5.0: 4/6, 4.8: 0/6 |
| 6 | coupled 10% | > 5.0 (5/6 at 5.0, i.e. > 1.61) | 4.8: 2/6 |
| 8 | coupled 10% | > 4.8 (5/6 at 4.8, i.e. > 1.79) | 4.6: 1/6 |
| 4 | uniform | 7.0 (1.74) | 6.5: 0/6 (matches the probe) |
| 4, k=6 | coupled 10% | 5.6 | 5.4: 3/6 |
| 4, k=10 | coupled 10% | 6.0 | 5.8: 5/6, 5.4: 4/6 |
| 4, k=12 | coupled 10% | 5.8 | 5.6: 5/6 |
| 4 | coupled 5% | > 6.0 (5/6 at 6.0) | 5.6: 3/6 |
| 4 | coupled 15% | 5.8 | 5.6: 5/6 |

Confirmation on seed 777, 16 trials (`small_confirm.jsonl`):

| config | l/d | successes | cost/LB |
|---|---|---|---|
| q=4, k=8, w=10% | 5.8 | 16/16 | 1.442 |
| q=4, k=8, w=10% | 5.6 | 14/16 | 1.393 |
| q=4, k=8, w=10% | 5.4 | 9/16 | 1.343 |
| q=4, k=8, w=10%, qclasses 0.4:2,0.9:3 | **5.8** | **16/16** | **1.386** |
| q=4, k=8, w=10%, qclasses 0.4:2,0.9:3 | 5.6 | 14/16 | 1.340 |
| q=3, k=8, w=10% | 7.2 / 7.4 | 16/16 / 16/16 | 1.419 / 1.458 |
| q=2, k=8, w=10% | 12 / 11.5 | 16/16 / 15/16 | 1.492 / 1.430 |
| q=5, k=8, w=10% | 5.2 | 14/16 | 1.501 |
| q=4, k=8, uniform | 7.0 | 16/16 | 1.739 |

At small scale, k between 6 and 12 makes no difference, and a 10% window beats 5%. The
transition is soft: 5.4–5.6d already decodes 9–14 of 16. Failures are stalls of the wave
(§3), and at d = 1K these are common.

## 3. Paper scale (n = 1,010,000, d = 10,000)

Freeze decoder, k = 8, w = 5% unless noted. Files: `paper1.jsonl` (seed 1, 3 trials; script `paper1.sh`),
`paper_tune2.jsonl` (seed 2, 8 trials), `paper_confirm777.jsonl` (seed 777, 8 trials).

| q | config | l/d | seed 1 (3) | seed 2 (8) | seed 777 (8) | cost/LB |
|---|---|---|---|---|---|---|
| 4 | plain | 5.0 | 3/3 | | | 1.236 |
| 4 | qclasses 0.4:2,0.9:3 | **5.0** | | **8/8** | **8/8** | **1.214** |
| 4 | qclasses 0.4:2,0.9:3 | 4.9 | | 5/8 | | 1.190 |
| 4 | qclasses, w = 8% | 4.9 | | 4/8 | | 1.179 |
| 4 | plain | 4.8 | 3/3 | | 5/8 | 1.187 |
| 4 | qclasses 0.4:2,0.9:3 | 4.8 | 3/3 | | | 1.167 |
| 4 | plain | 4.7 | 1/3 | | | 1.162 |
| 4 | plain | 4.6 | 0/3 | | | 1.138 |
| 4 | + decimation (|LLR| order, 0.5%/step) | 4.7 | 1/3 | | | 1.162 |
| 4 | + decimation (ones only, 2%/step) | 4.7 | 1/3 | | | 1.162 |
| 4 | w = 3% | 4.7 | 0/3 | | | 1.162 |
| 4 | k = 6 | 4.8 | 0/3 | | | 1.187 |
| 4 | k = 10 | 4.7 | 0/3 | | | 1.162 |
| 4 | qclasses 0.15:1,0.6:2,1.2:3 | 4.8 | 0/3 (fails in 23 s) | | | 1.153 |
| 4 | qclasses 0.6:2,1.2:3 | 4.8 | 0/3 (fails in 36 s) | | | 1.158 |
| 3 | plain | 6.0 | 1/3 | | | 1.176 |
| 3 | plain | 5.8 | 0/3 | | | 1.137 |
| 2 | plain | 9.5 | 2/3 | | | 1.175 |
| 2 | plain | 9.0 | 0/3 | | | 1.113 |

**Headline: q = 4, k = 8, w = 5%, mod 2/3 at the edges, l = 5.0d.** That is 9.83 bits per
element, 1.214× LB, 8/8 on seed 777 and 8/8 on seed 2. The nearest failing settings are 4.9d
(5/8 on seed 2) and 4.8d plain (5/8 on seed 777).

**Where the remaining 21% goes, at 5.0d.**
* The bulk rows carry information margin: bulk λ = 1.68, so H(Pois(1.68) mod 4) ≈ 1.95 bits.
  The bulk-equivalent row count is 4.75d, which gives 9.27 bits per element vs 8.09 needed,
  a margin of about 1.145. [No result file is kept for these margin figures; they are worked out
  by hand from `lambda_bulk` in `paper_confirm777.jsonl`.]
* The boundary ramp adds about 5% of rows.
* Raw instead of entropy-coded symbols adds about 4% (`entq_over_lb` = 1.170).
* At 4.8d the bulk margin is only about 1.10, so the BP wave works within about 10% of the
  information limit in the bulk. The rest of the gap is the tail of the stall probability.

**Why near-threshold trials fail.** `diag1.log` (not kept; its outcome is given here) follows a failing trial at 4.8d on seed 777.
Both decoding waves advance normally for about 18 segments, then stop: 334K of 1.01M
candidates are left undecided, and the next segments freeze 50, 1 and 1 variables. Nothing
was frozen wrongly. This is a genuine local stall (a locally denser stretch), not a
scheduling artefact. The stalled middle region still holds more information than its own
lower bound: 17.5K rows × 2 bits ≈ 35K bits vs log2 C(334K, 3661) ≈ 29K bits. BP just
cannot finish it. Wave-front decimation, in either variant, did not convert any stalls.

## 4. Boundary cost (item 4)

* Moderate per-row moduli are free in threshold and save 1.7–2%: mod 2 where λ_j < 0.4, mod 3
  where λ_j < 0.9. This is 1,094 + 1,368 rows at 4.8d, saving 1.65K bits. It took
  1.187 → 1.167 at 4.8d (3/3) and 1.236 → 1.214 at 5.0d (8/8, 8/8). At small scale it took
  1.442 → 1.386 at 5.8d (16/16).
* **Aggressive moduli kill the seed.** Sending nothing (q=1) for λ < 0.15, or mod 2 up to
  λ = 0.6, makes all trials fail within 23–36 s: the wave never starts. The lightly loaded edge
  rows *are* the seed, and they need their information.
* Window: at paper scale 5% is best. 3% fails at 4.7d (0/3), and 8% with qclasses at 4.9d gives
  4/8 vs 5/8 for 5%. At small scale 10–15% beats 5%.
* One-sided termination was not tried (see open ideas).

## 5. Runtime (item 5)

* Paper scale: 165–207 s average per decode and 200–290 s maximum at 4.9–5.0d. Each decode is
  single-threaded, with 3 decodes running concurrently on a shared machine (load ≈ 11). That is
  about 390 BP iterations with the freeze schedule. The window just above threshold costs
  more: 4.8d needs about 670–810 iterations. Failing trials stop after 50–300 s (patience 3).
* Small scale: 4–9 s per decode.
* Speedups that mattered, at small scale with 5.5d:
  * denormal clamp, about 4×;
  * lazy check schedule, about 1.2×;
  * freeze/sliding-window schedule, 8.4 s → 3.2 s (2.6×), with the same threshold (6/6 at 5.6).
  * [No timing file is kept for these three speedups.]
* This matches the integer-counter coupled BP (1–3.5 min in REPORT §5) and needs no further
  work. Further speed would come from the remaining global per-iteration passes (variable
  update, hard-decision check), which are O(current graph).

## 6. Unknown d (item 6)

* Recommended: Alice sends `|A|` (≤ 32 bits, under 0.04% of LB at paper scale). Bob knows `|B|`,
  so d is exact. The headline numbers assume this. The 32 bits are not included in the cost,
  which follows the l·log2 q + 64 formula; including them adds 0.0004× at paper scale and
  0.004× at small scale.
* Without it, Σy = k·d is lost. Bob can still estimate d by ML from the mod-q counter histogram
  (`dest=1`), because the row loads `λ_j = d·mass_j` are known up to the factor d. At small scale
  the estimate is within ±4.5% (worst of 16 trials).
* Sensitivity (`small_dsens.jsonl`, q=4, 5.8d, w=10%, 16 trials, seed 777, `dcheck=0`): the
  decoder is insensitive to the prior. It decoded 16/16 with the prior's d off by
  −10%, −3%, 0, +3% and +10%, and 16/16 with the ML estimate. There were no silent errors with
  `dcheck=0` either (the mod-q constraints alone suffice in practice).

## 7. What failed, and why

* **Undamped / flooding-only BP** (probe): diverges or needs too many iterations. Damping 0.5
  with the freeze schedule works.
* **Plain `sc_sim`-style decimation** (re-initialising BP after fixing the 2% most confident)
  wastes iterations. Those variables are already decided, and fixing them gives little new
  information, because exact peeling under mod q only fires when `u < q`. It was replaced by the
  freeze schedule (`screen1.jsonl`, not kept; run with the old schedule `bp_iters=1000 bp_rounds=2`: same
  threshold within the 3-trial resolution, 3–10× slower per failing trial).
* **Wave-front decimation** (fixing the most confident undecided variables, or the most likely
  ones, when stuck) never converted a stall at 4.7d paper scale (1/3 with it, 1/3 without).
* **Larger k** does not help: k = 10 fails at 4.7d, where k = 8 decodes 1/3. **Smaller k**
  (k = 6) fails at 4.8d (0/3 vs 3/3). k = 8 is the sweet spot at paper scale. At small scale
  k = 6–12 are equal.
* **Smaller windows** (3%) and **larger windows** (8%) are worse at paper scale. Aggressive
  boundary moduli fail, as described in §4.
* **q ≥ 5**: the row count barely drops while the bits per row grow, so they are worse in bits.
  q = 8 needs about 4.8d at small scale, close to integer counters (5.0d), and costs 1.79×.
* **Small-scale target 1.30×**: missed (1.386×). At d = 1K the per-window counts fluctuate by
  ±10%, and the wave stalls. Paper scale is 0.17× better at the same structure.

## 8. Open ideas (best first)

1. **Second-chance message on failure.** About 40% of trials fail at 4.8d, and failures are
   detected by the hash. The stalled region is identifiable from Bob's side (undecided rows),
   but in a strictly one-way setting Alice cannot know it. If one extra round is allowed, Bob
   names the stalled row interval and Alice sends those rows mod a coprime q' (CRT). In the
   diagnosed failure that is about 17.5K rows × 1.58 bits ≈ 0.34× LB. At p_fail ≈ 0.4 the
   expected cost at 4.8d is about 1.19 + 0.4·0.34 ≈ 1.32×, which is worse than 5.0d one-shot.
   It only pays if the patch is much smaller, e.g. if it only resends the rows at the stalled
   fronts.
2. **Larger d.** Stall probability falls with d (more elements per window). At d = 100K the
   one-shot threshold should approach the 4.6–4.7d region (about 1.15×). This is untested,
   because it needs about 2 GB per instance and longer runs.
3. **Entropy-code only the boundary** (or use finer per-row moduli, e.g. mixed q = 3/4 rows in
   the ramp). The raw-vs-entropy gap is 3.7% at 5.0d, and most of it sits in the ramp.
   Aggressive raw moduli failed, but coding the edge rows near H(Y mod q) would keep their
   information.
4. **One-sided termination.** Only one end lightly loaded (e.g. tail-biting on the right with a
   seed on the left) would halve the boundary rate loss, at twice the wave travel. This is
   promising at paper scale, where 5% windows give about 20 windows per chain.
5. **Bulk modulus mix** (some rows mod 3, some mod 5) as a fine rate knob between the l/d grid
   points.

## 9. Repro

What is kept:

* Code: `msim.cpp`.
* Runners (in `runs/`): `build.sh` (builds the binary, and the reference `sc_sim` from `sc_study`), `paper.sh`, `paper1.sh` (the first look at paper scale, writes `paper1.jsonl`), `small.sh`, and the exact batches `batch4.sh`, `batch6.sh`, `batch7.sh`.
* Results (in `runs/`): `paper1.jsonl`, `paper_tune2.jsonl`, `paper_confirm777.jsonl` (paper scale), `small_confirm.jsonl`, `small_dsens.jsonl` (small scale).
* Tools: none; each jsonl line is one setting and can be read directly.

Development runs, logs and duplicates (the regression check, the screens and the stall diagnostic) were removed on 2026-11-23; their outcomes are in the text.

All scripts run in WSL and find the study folder from their own location. Binaries go to `/tmp/cs/modq/` and are rebuilt when missing
(`build.sh`, `BIN=` name). Results are appended to the jsonl files named below. Run the
commands from inside `runs/`, or from Windows as `MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu -- bash <dir>/<script>`, where
`<dir>` is `<limit_study>/oneway/archive/modq/runs`.

* Paper scale, generic: `TRIALS=8 SEED=777 OUT=x.jsonl bash paper.sh "modq=4 k=8 matrix=sc wfrac=0.05 ratio=5.0 qclasses=0.4:2,0.9:3"`.
  The base options in `paper.sh` are
  `n=1000000 d=10000 threads=3 decoder=bp lazy=1 warm=1 dec_sure=25 dec_frac=0 bp_iters=40 bp_rounds=400`.
  `batch4.sh`, `batch6.sh` and `batch7.sh` are the exact batches behind `paper_tune2.jsonl`,
  `paper_confirm777.jsonl`, `small_confirm.jsonl` and `small_dsens.jsonl`.
  `paper.sh` with its defaults (3 trials, seed 1) also writes `paper1.jsonl`; the run that made the file is `paper1.sh`.
* Small scale, generic: `SEED=777 bash small.sh "modq=4 k=8 matrix=sc wfrac=0.1 ratio=5.8 qclasses=0.4:2,0.9:3"`.
* Note: the `n=` key is |A| (sc_sim convention), so n = 100000 / 1000000 means |B| = 101,000 / 1,010,000.
