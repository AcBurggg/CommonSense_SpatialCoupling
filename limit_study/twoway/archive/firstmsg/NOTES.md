# firstmsg: a cheaper first message, and k / ratio re-optimised for the bt decoder

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`, and the verifier's re-runs in `verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

`sim.cpp` is a copy of `../combined_bt/sim.cpp`
with three opt-in first-message levers. With the new flags off it reproduces combined_bt field for
field. Nothing outside this directory was modified.

## Bottom line

Evaluation seeds 7, 13 and 424242, 8 trials each (24 instances per row). Every row decoded both sets
on 24/24 instances, with 0 silent errors and 0 detected failures.

| case | scheme | k | ratio | KB per seed | KB mean | x LB | rounds | first | r1 | later resid. | verification |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sym | combined_bt best (my binary, flags off) | 5 | 5.0 | 5.610 / 5.510 / 5.630 | 5.583 | 2.76 | 7.50 | 2.801 | 1.739 | 0.715 | 0.326 |
| sym | (a) only: re-tuned SW code | 5 | 5.0 | 5.520 / 5.420 / 5.530 | 5.490 | 2.72 | 6.58 | 2.709 | 1.739 | 0.715 | 0.326 |
| sym | (b) only: k=4, base SW | 4 | 6.0 | 5.310 / 5.410 / 5.350 | 5.357 | 2.65 | 7.04 | 2.824 | 1.684 | 0.693 | 0.154 |
| sym | k=4 + re-tuned SW code | 4 | 6.0 | 5.290 / 5.360 / 5.300 | 5.317 | 2.63 | 7.62 | 2.784 | 1.684 | 0.693 | 0.154 |
| sym | **k=4 + SW code + Bob-side priors (best robust)** | **4** | **6.0** | **5.240 / 5.310 / 5.250** | **5.267** | **2.61** | 7.71 | 2.735 | 1.684 | 0.693 | 0.154 |
| sym | same, one ratio step lower (cliff check) | 4 | 5.5 | 5.050 / 5.350 / 5.170 | 5.190 | 2.57 | 7.50 | 2.595 | 1.637 | 0.775 | 0.183 |
| asym | combined_bt best (my binary, flags off) | 5 | 4.5 | 3.590 / 3.580 / 3.620 | 3.597 | 1.77 | 5.46 | 2.791 | 0.688 | 0.089 | 0.030 |
| asym | k=4 + re-tuned SW code | 4 | 5.5 | 3.400 / 3.410 / 3.400 | 3.403 | 1.68 | 4.83 | 2.785 | 0.554 | 0.056 | 0.008 |
| asym | **k=4 + SW code + Bob-side priors (best robust)** | **4** | **5.5** | **3.320 / 3.320 / 3.320** | **3.320** | **1.64** | **4.58** | 2.702 | 0.554 | 0.056 | 0.008 |
| asym | same, ratio 5.0 (cliff check) | 4 | 5.0 | 3.540 / 3.450 / 3.550 | 3.513 | 1.73 | 5.42 | 2.556 | 0.640 | 0.235 | 0.081 |
| asym | same, ratio 4.5 (fewest bytes; 4.25 fails) | 4 | 4.5 | 3.270 / 3.250 / 3.260 | 3.260 | 1.61 | 5.21 | 2.428 | 0.615 | 0.156 | 0.062 |

LB = 2.02 KB (sym) and 2.03 KB (asym). KB is `avg_total_best_KB`, the mean over successful runs.
Columns:
- first: the three SW planes, including hashes and NACK increments.
- r1: Bob's first residual.
- later resid.: everything after r1 except S_A verification, i.e. r2, r3+, the final message and
  the set hash.
- verification: all S_A suspect hashes, counts, answers and the overflow list (`avg_verify_KB`).

- **Symmetric: 5.58 to 5.27 KB (-5.7%), from 2.76x to 2.61x LB, at the same round count (7.5 to
  7.7).** It wins on every seed, by 0.20-0.38 KB. Most of the gain comes from (b), k=4: -0.23 KB.
  (a) adds -0.09 KB, of which the SW code re-tune is -0.04 and the Bob-side priors -0.05.
- **Asymmetric: 3.60 to 3.32 KB (-7.7%), from 1.77x to 1.64x LB, in fewer rounds (5.46 to 4.58).**
  This is the first real asymmetric gain on this stack: combined_bt only tied combined. k=4 at
  ratio 5.5 with the re-tuned SW code gives -0.19 KB; I did not run base SW at k=4 on the
  evaluation seeds. The Bob-side priors then give another -0.08 KB.
- **The reproduction is field for field.** My binary with the new flags off, on the same seeds,
  matches combined_bt's own `../combined_bt/runs/results.jsonl` rows (`sym_btp`, `asym_btp`) on all 107 keys except
  avg_secs. `repro_check.sh` (`repro_check.log`) also checks 5 more configurations against a fresh
  build of `combined_bt/sim.cpp`: two small-scale configs, the full-scale sym and asym bt configs,
  plain jd at k=4, and plain bp defaults. All are IDENTICAL on 107-108 keys.

## (a) The first message against its entropy

### Where the gap is

Targets are in KB at combined_bt's point (k=5, ratio 5, l=10000). The model entropy is per-row
Skellam (`ent.py`). The "Bob-side" target is the cross-entropy of the true bits under the element-BP
priors (`p*_Hx`, measured). (No result file is kept for the model entropies, here or in the
table at the final point below; `python ../ent.py` computes them.)

| plane | sent (combined_bt) | model entropy | with Bob-side priors | gap (sent - model) |
|---|---|---|---|---|
| 0 (raw parity) | 1.254 | 1.233 | 1.233 | +0.021 |
| 1 (SW, alpha 1.08) | 1.130 | 1.017 | 1.011 | +0.113 |
| 2 (SW, alpha 1.50) | 0.417 | 0.275 | 0.253 | +0.142 |
| total | 2.801 | 2.525 = H(y mod 8) | 2.497 | +0.276 (10.9%) |

- **H(y mod 8) ≈ H(y).** H(y mod 8) = 2.525 KB against H(y) = 2.530 KB, so the mod-8 view loses
  essentially nothing.
- **Most of the gap is code inefficiency, not the target.** Plane 2's 50% margin alone is half of
  it. Plane 0 is sent raw at 1 bit per counter, so its gap is only the parity's slight
  predictability.

### What I tried

1. **Re-tuning the SW margins and LDPC degree profile** (SW-only, seed 1, 48 instances per cell).
   The grid scripts `profgrid.sh`, `prof4.sh`, `swtune2.sh` and their trace `sw.jsonl` are not kept;
   the chosen profiles and margins are in `runs/final.sh` and `runs/final2.sh`, and the k=4
   plane-2 figures of item 2 (-26%, -48%) are also in `runs/results.jsonl`. The variable-degree mixture is degree 2 with
   probability f2, degree dmax with probability fh, else 3. Plane 2 got its own profile (new keys
   `sw_dv2 sw_f2b sw_fhb sw_dmax2`).
   - **k=5, ratio 5:** plane 1 works best with f2=0.45, fh=0.05, dmax=20 at alpha 1.06. That is
     1.083 KB with 0.00 NACKs, against 1.120 KB with 0.44 NACKs.
   - **Plane 2 at k=5:** alpha2 1.5 to 1.3, 0.418 to 0.364 KB, at about 0.1 NACKs.
   - **First message at k=5: 2.792 to 2.704 KB on seed 1, and 2.801 to 2.709 KB on the evaluation
     seeds.** NACK rounds also drop, and total rounds go from 7.50 to 6.58.
   - **At k=4, ratio 6 the base code was already close:** 2.832 KB. The best plane-1 profile there is
     f2=0.45, fh=0.1, dmax=12 at alpha 1.06. Plane 2 works best with dv 4, f2b=0.2 and no high-degree
     variables at alpha2 1.3. Together they give 2.781 KB.
   - Margins below about 1.04 trade bits for NACK rounds, as combined_bt found.
   - A degree-4 base profile for plane 1 is much worse: 14 NACKs per run.
2. **Bob-side priors from his own set (`sw_bp`).** This targets H(y | Bob's set) rather than the
   per-row H(y | M1_B). Before decoding plane p, Bob runs sum-product BP over his own ~|B|
   candidates:
   - His prior on each candidate is dB/|B|.
   - Each row has a cyclic mod-2^p check on the residue y mod 2^p, which he already holds, with
     Poisson(k dA / l) noise from A\B.
   - He then takes each row's marginal of y mod 2^(p+1) as the prior LLR for bit p of M1_A.

   **It is honest:** it uses Bob's set, the public matrix and counts, and the planes he received.
   Alice's syndrome size is a fixed public function (alpha2 x the Skellam plane entropy, tuned on
   seed 1).
   - **Plane 1 (view y mod 2):** the cross-entropy falls only 0.3-0.8% sym and 2.3% asym.
     Parity alone carries almost no element-level evidence, so this is not used.
   - **Plane 2 (view y mod 4):** the gain grows as load falls:

     | point | cross-entropy, before | cross-entropy, after | change |
     |---|---|---|---|
     | k=5, ratio 5 | 0.221 | 0.202 | -9% |
     | k=4, ratio 6 | 0.113 | 0.083 | -26% |
     | asym, k=4, ratio 5.5 | 0.103 | 0.054 | -48% |

     The last row is large because Bob's 2000 uniques are well determined. These numbers need
     60 BP iterations with damping 0.3; 30 undamped iterations give less.
   - **Exploited by lowering alpha2:** to 1.0 sym and 0.8 asym. Plane 2 shrinks 0.227 to 0.179 KB
     sym and 0.213 to 0.130 KB asym, with 0.1-0.4 NACKs.
3. **A mod-4 protocol (`sw_q=4`): negative.** This drops plane 2 and runs everything mod 4. It is
   0/4 at ratio 5.0 and 0/4 at 5.5, with about 300 suspects per run. The first message would be
   2.36 KB, but Bob's bt decode cannot recover the sign of the |y| = 2 rows. This is costlayer's
   finding again, now with the bt decoder.

### Remaining first-message gap at the final symmetric point (k=4, ratio 6, l=12000)

| plane | sent | model entropy | with Bob-side priors |
|---|---|---|---|
| 0 (raw) | 1.504 | 1.424 | 1.424 |
| 1 | 1.053 | 0.978 | 0.977 |
| 2 | 0.179 | 0.169 | 0.123 |
| total | 2.735 | 2.571 = H(y mod 8) | 2.525 |

The gap is now +0.164 KB (6.4%) over H(y mod 8), against +0.276 KB (10.9%) before. What is left:
- **About 0.08 KB is plane 0 sent raw.** At load 0.67 the parity is predictable: H0 = 0.949 bits.
  A syndrome code would need m/n ≈ 0.96-0.99, a near-rate-0 channel code over BSC(0.37), which
  sparse LDPC/BP handle badly. I did not implement it. The prize is at most ~0.05 KB.
- **About 0.08 KB is plane-1 margin and NACKs** (7-8%). This is finite-length (n = 12000) LDPC loss.
- Hashes and the header come to about 0.016 KB.

## (b) k x ratio sweep (tuning seed 1, 8 trials, base SW unless marked; `sweep.jsonl`)

Symmetric:

| k | ratio | ok | rounds | KB | first | r1 | rest | verify | suspects | H(y mod 8) |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 7.0 | **0/8** | - | - | - | - | - | - | 40 | 2.42 |
| 3 | 8.0 | 5/8 | 12.2 | 5.50 | 3.126 | 1.570 | 0.812 | 0.071 | 13 | 2.58 |
| 3 | 9.0 | 8/8 | 11.75 | 5.61 | 3.387 | 1.614 | 0.608 | 0.039 | 6 | 2.72 |
| 4 | 4.5 | 1/8 | 10.0 | 6.15 | 2.396 | 1.512 | 2.259 | 0.609 | 105 | 2.17 |
| 4 | 5.0 | 5/8 | 9.4 | 6.04 | 2.550 | 1.569 | 1.936 | 0.545 | 102 | 2.32 |
| 4 | 5.5 | 8/8 | 7.75 | 5.54 | 2.682 | 1.645 | 1.210 | 0.267 | 38 | 2.45 |
| 4 | 5.75 | 8/8 | 7.38 | 5.39 | 2.759 | 1.662 | 0.974 | 0.191 | 27 | 2.51 |
| **4** | **6.0** | 8/8 | 7.00 | **5.37** | 2.830 | 1.694 | 0.846 | 0.148 | 21 | 2.57 |
| 4 | 6.25 | 8/8 | 7.25 | 5.38 | 2.911 | 1.708 | 0.757 | 0.138 | 20 | 2.63 |
| 4 | 6.5 | 8/8 | 6.88 | 5.41 | 2.969 | 1.727 | 0.717 | 0.132 | 19 | 2.69 |
| 4 | 7.0 | 8/8 | 6.88 | 5.49 | 3.111 | 1.767 | 0.613 | 0.139 | 20 | 2.80 |
| 5 (combined_bt) | 4.5 / 5.0 / 5.5 | 8/8 | 9.75 / 6.62 / 6.75 | 6.00 / 5.58 / 5.79 | 2.64 / 2.78 / 2.95 | | | | 67 / 47 / 47 | 2.36 / 2.53 / 2.68 |
| 5 + SW re-tune | 4.75 / 5.0 | 8/8 | 7.0 / 6.12 | 5.49 / 5.50 | 2.624 / 2.699 | 1.704 / 1.739 | | | 38 / 47 | |
| 6 | 4.5 | 4/8 | 17.5 | 6.71 | 2.965 | 1.818 | 1.906 | 0.750 | 234 | 2.51 |
| 6 | 5.0 | 8/8 | 9.0 | 6.14 | 3.038 | 1.909 | 1.190 | 0.484 | 68 | 2.69 |
| 7 | 5.0 | 8/8 | 16.0 | 6.87 | 3.350 | 2.056 | 1.469 | 0.659 | 91 | 2.83 |
| 4 + SW re-tune | 5.5 / 6.0 / 6.5 | 8/8 | 8.25 / 7.25 / 6.88 | 5.49 / **5.32** / 5.36 | 2.638 / 2.782 / 2.917 | | | | | |
| 4 + SW + sw_bp | 5.5 / 6.0 | 8/8 | 8.25 / 7.00 | 5.46 / **5.27** | 2.601 / 2.726 | | | | | |

The k=6 and k=7 rows are with untuned SW, which NACKs 1.5-5 times there. Even at entropy they lose,
because their first message plus r1 already exceeds k=5's.

Asymmetric (dA=200, dB=2000, max_rounds 40):

| k | ratio | ok | rounds | KB | first | r1 | rest | suspects |
|---|---|---|---|---|---|---|---|---|
| 3 | 6.0 | 7/8 | 12.3 | 3.97 | 2.700 | 0.636 | 0.640 | 3.4 |
| 4 | 4.0 | **0/8** | - | - | - | - | - | 9 |
| 4 | 4.25 | **0/8** | - | - | - | - | - | 16 |
| 4 | 4.5 | 8/8 | 5.25 | 3.39 | 2.518 | 0.617 | 0.257 | 10 |
| 4 | 4.75 | 8/8 | 5.62 | 3.67 | 2.595 | 0.682 | 0.395 | 18.5 |
| 4 | 5.0 | 8/8 | 6.0 | 3.64 | 2.686 | 0.631 | 0.321 | 12 |
| 4 | 5.5 | 8/8 | 4.0 | 3.44 | 2.824 | 0.555 | 0.057 | 0.5 |
| 4 + SW + sw_bp | 4.5 / 5.0 / 5.5 | 8/8 | 5.0 / 5.5 / 3.75 | 3.30 / 3.51 / **3.30** | 2.421 / 2.556 / 2.689 | | | |
| 5 (combined_bt) | 4.5 | 8/8 | 4.38 | 3.60 | 2.770 | 0.694 | 0.136 | 5.2 |

**Mechanism: why k=4 at a higher ratio wins, and why k=3 and k>=6 lose.**
- **For a fixed sketch, per-counter entropy depends only on the load.** With k=4 at ratio 6.0 the
  load is k(dA+dB)/l = 0.67 per counter (1.71 bits), against 1.0 (2.02 bits) for k=5 at ratio 5.
  So l grows 20% while the first message grows only about 1%: 2.83 against 2.80 KB base.
- **Every later message is cheaper at the lower load.** The residuals are mod-8 messages over a
  lighter sketch, and each element touches only 4 counters. r1 falls 1.74 to 1.68 and r2 0.48 to
  0.39. Bob's round-1 decode commits fewer hallucinations, so S_A suspects fall 47 to 21 and
  verification 0.33 to 0.15 KB.
- **The decoder needs enough checks per element, so k=4 cannot go as far down in ratio.**
  - At k=4 and ratio <= 5, a hallucination equilibrium sets in: about 280 false commits per side,
    mostly mirrored common pairs, and a residual stuck at about 410 nonzero rows (one verbose
    debug trial, `dbg.sh 4 5.0`; the script and its output are not kept).
  - At k=3 this already happens at ratio 5-7. Bob's first decode gets only 70% of his elements
    with 50 false commits, and the false commits then grow every round.
- **k >= 6 decodes well but pays per counter.** At the same ratio the load is higher, so both the
  first message and r1 grow: k=6 at 5.0 has first 3.04 and r1 1.91.
- **Net,** k=4 has a flat optimum at ratio 5.75-6.5. The extra counters buy a cleaner ping-pong,
  which outweighs the extra first-message bits.

**Robust point, with the cliff checked one step below:**
- **Symmetric: k=4, ratio 6.0.**
  - On full-scale seed 1, ratio 5.5 is 8/8, 5.0 is 5/8 and 4.5 is 1/8. Ratio 5.5 is also 24/24
    on the evaluation seeds (5.19 KB).
  - Small-scale stress (n=20000, dA=dB=200, 64 trials, seeds 5 and 6; `stress.jsonl`):
    - ratio 6.0: 127/128, with 1 genuine detected failure that also fails with max_rounds 20,
      and 0 silent errors;
    - ratio 5.5: 115/128 (121/128 with max_rounds 20), with 0 silent errors.
  - For comparison, combined_bt's k=5 at ratio 5.0 gave 125/128 in the same test. So 6.0 is the
    robust choice, and 5.5 trades ~0.08 KB for a visible failure rate.
- **Asymmetric: k=4, ratio 5.5.** Both 5.0 and 4.5 below it succeed 24/24 on the evaluation
  seeds. Ratio 4.5 is the cheapest (3.26 KB), but it sits directly on the cliff: 4.25 and 4.0 are
  0/8. The asym cost is non-monotone in ratio: 4.5 < 5.5 < 5.0 ≈ 4.75. At 5.0 and 4.75 the
  suspects (12-18) and rounds rise. This is consistent across seeds, but I have no clean
  explanation for it.

## Reproduce

Files:
- Code: `sim.cpp`.
- Runners (`runs/`): `build.sh`, `run.sh` (one row), `repro_check.sh`, `final.sh`, `final2.sh`,
  `finals2.sh` (runs `final2.sh` on seeds 7, 13, 424242 into `results.jsonl`, and on seed 1 into `sweep.jsonl`), `sweepk.sh`, `stress.sh`, `stress2.sh`; the verifier's `verify/verify.sh` and `verify/stress.sh`.
- Results: `runs/results.jsonl` (evaluation seeds), `runs/sweep.jsonl` (k x ratio sweep),
  `runs/stress.jsonl` (small-scale stress), `runs/repro_check.log` (reproduction check);
  `verify/results.jsonl` and `verify/stress.jsonl` (verifier, fresh seeds).
- Tools: `report.py` (tables above), `summ.py` (stress rows), `ent.py` (entropy table),
  `verify/summ.py` (verifier means).
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the SW-only tuning (`sw.jsonl` and its scripts, not kept) and the debug trial.

Commands, from inside `runs/` in WSL (the scripts build into WSL `/tmp/cs/<name>/sim`):

```bash
bash build.sh                 # firstmsg (+ combined_bt if missing) -> /tmp/cs/<name>/sim
bash repro_check.sh           # flags off == ../../combined_bt/sim.cpp on 5 configs (repro_check.log)
bash final.sh 7; bash final.sh 13; bash final.sh 424242     # cbt, (a), (b), (a)+(b) rows -> results.jsonl
bash final2.sh 7; ...         # sw_bp rows -> results.jsonl
bash finals2.sh              # final2.sh on all four seeds in one go: 7, 13, 424242 -> results.jsonl, seed 1 -> sweep.jsonl
python3 ../report.py          # tables above, plus the field-for-field check against ../../combined_bt/runs/results.jsonl
# tuning (seed 1): sweepk.sh (k x ratio, sweep.jsonl), stress.sh / stress2.sh (stress.jsonl), ../ent.py (entropy table)
# the SW-only tuning scripts and their trace sw.jsonl are not kept (also bg*.sh, swbp*.sh, nsw4.sh: not kept)
```

Best commands:

```bash
# symmetric, best robust: 5.27 KB = 2.61x LB, 7.7 rounds (fresh seeds 7/13/424242)
sim n=100000 dA=1000 dB=1000 k=4 trials=8 matrix=uniform ratio=6.0 ctx=1 first=sw sethash=1 \
  sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 \
  sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 \
  sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0
# asymmetric, best robust: 3.32 KB = 1.64x LB, 4.6 rounds: the same with
#   dA=200 dB=2000 ratio=5.5 max_rounds=40 sw_alpha2=0.8
# (b) only, no new code: k=4 ratio=6.0 with combined_bt's exact flags gives 5.36 KB
```

(`final2.sh` passes combined_bt's stack first and then these overrides. The last value of a key
wins, so this command is equivalent.)

## Caveats

- **Tuning was on seed 1 only:** k, ratio, SW margins, profiles, sw_bp iterations and alpha2. The
  evaluation seeds 7, 13 and 424242 are the same ones combined_bt reported, so neither side is
  fresh. Seed 1 was slightly pessimistic for k=4: 5.27 on seed 1 against 5.27 mean on the
  evaluation seeds for the final sym config, and 3.30 against 3.32 asym.
- **The sample is small.** There are 8 trials per seed and 24 instances per row. The small-scale
  stress gives about 1/128 detected failures at the chosen sym point, which is no worse than
  combined_bt, but 24/24 does not certify a low failure rate.
- **The rate is public, not adaptive.** Alice's plane-2 syndrome size is alpha2 x the model
  entropy, a function of public parameters calibrated on seed 1. Bob's per-instance gain varies,
  and NACK increments cover the tail (0.1-0.4 NACKs per run, each 2 messages). Bob's own entropy
  estimate (`p2_Hself`) tracks the truth (`p2_Hx`) within a few percent in the rows I checked, for
  example 0.0850 against 0.0834 at sym k=4, ratio 6. A Bob-requested rate would be
  tighter but costs a round.
- **sw_bp costs CPU.** Bob's BP over ~101k candidates for 60 iterations is a few seconds per
  instance. It does not add messages.
- **Inherited conventions** (combined_bt / combined):
  - both parties know dA and dB;
  - averages cover successful runs;
  - the verdict ack is uncounted and h(D_A) placement can add up to 1 uncounted message;
  - hash false-accepts are emulated against the truth;
  - the SW plane hash test is simulated as equality with the truth;
  - the FINISHED rule is a simulator convention.
- **Not run:** paper scale (n = 1M), coupled matrices, irregular per-element degrees (a k=4/5 mix;
  a natural next step given the flat k optimum), a plane-0 syndrome code, and bt re-tuning for k=4.
  The bt margins, commit rule and sa_float are unchanged from combined_bt.
- **The sw_bp diagnostic keys** (`p1_*`, `p2_*`: Hmodel, Hx, Hself, m0, sent) are printed for every
  run. They are appended after combined_bt's keys and do not change them.
