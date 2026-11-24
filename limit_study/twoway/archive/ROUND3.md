# Two-way SetX, round 3: three levers on top of combined_bt

*Layout (2026-11-23): this summary is in `twoway/archive/`, next to the folders it describes (`firstmsg/`, `r1sw/`, `later/`, `round3/`). In each of them code and notes are at the top, scripts and result files in `runs/`, and verifier re-runs in `verify/`; commands are run from inside `runs/`, with the tools of that folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

Setting as before: n = |A ∩ B| = 100000, uniform matrix. Two cases:
- symmetric: dA = dB = 1000, LB 2.02 KB;
- asymmetric: dA = 200, dB = 2000, LB 2.03 KB, max_rounds 40.

KB is averaged over successful trials and computed as `avg_first_all_KB + avg_r1_KB + avg_rest_KB`,
because `avg_total_best_KB` is printed to only 2 decimals.

The reference is combined_bt's best command. On the verifiers' fresh seeds 31337 / 2718 / 555 it
gives:
- symmetric: **5.567 KB = 2.76x LB, 7.46 rounds**;
- asymmetric: **3.590 KB = 1.77x LB, 5.34 rounds**.

Every lever was explored by a builder, tuning on seed 1 only. An adversarial verifier then rebuilt
both binaries and reran them on the fresh seeds above.

## Bottom line

**All three levers survived verification. They stack almost additively in the symmetric case,
and barely at all in the asymmetric case.**

| lever | case | verified KB (31337 / 2718 / 555) | mean | x LB | rounds | vs combined_bt | success | verdict |
|---|---|---|---|---|---|---|---|---|
| combined_bt (reference) | sym | 5.570 / 5.550 / 5.580 | 5.567 | 2.76 | 7.46 | - | 24/24 | reference |
| **firstmsg** (k=4, ratio 6.0, tuned SW, sw_bp=2) | sym | 5.250 / 5.260 / 5.310 | **5.273** | **2.61** | 7.50 | **-0.294 (-5.3%)** | 24/24 | confirmed |
| **r1clip=1** (k=5, ratio 5.0) | sym | 5.414 / 5.409 / 5.433 | **5.419** | **2.68** | 7.46 | **-0.147 (-2.6%)** | 24/24 | confirmed |
| **later_pool=1** (k=5, ratio 5.0) | sym | 5.553 / 5.531 / 5.543 | 5.542 | 2.74 | 7.46 | -0.024 (-0.4%) | 24/24 | confirmed |
| later pool + pq2 + end + sw_alpha=1.12 | sym | 5.581 / 5.559 / 5.589 | 5.576 | 2.76 | **6.00** | +0.010, **-1.46 rounds** | 24/24 | confirmed; the rounds come mostly from combined_bt's sw_alpha knob |
| combined_bt (reference) | asym | 3.590 / 3.600 / 3.580 | 3.590 | 1.77 | 5.34 | - | 24/24 | reference |
| **firstmsg** (k=4, ratio 5.5, alpha2 0.8) | asym | 3.300 / 3.340 / 3.320 | **3.320** | **1.64** | **4.33** | **-0.270 (-7.5%)** | 24/24 | confirmed |
| **r1clip=1** (k=5, ratio 4.5) | asym | 3.495 / 3.505 / 3.494 | 3.498 | 1.72 | 5.34 | -0.093 (-2.6%) | 24/24 | confirmed |
| later_pool=1 | asym | 3.586 / 3.594 / 3.582 | 3.587 | 1.77 | 5.34 | -0.003 | 24/24 | confirmed |

No row has a silent error or a detected failure.

**Stacked configuration** (built and run for this synthesis; not adversarially verified yet). It
combines firstmsg's k=4 point, r1clip=1 and later_pool=1, and runs from one merged binary
(`round3/sim.cpp`):

| case | seeds | KB per seed | mean KB | x LB | rounds | success | first / r1 / r2 / later+verif (verif) |
|---|---|---|---|---|---|---|---|
| sym stacked | 31337 / 2718 / 555 (fresh) | 5.074 / 5.045 / 5.102 | **5.074** | **2.51** | 7.42 | 24/24, 0 silent, 0 det | 2.727 / 1.533 / 0.385 / 0.429 (0.124) |
| sym stacked | 7 / 13 / 424242 | 5.043 / 5.150 / 5.077 | 5.090 | 2.52 | 7.79 | 24/24, 0 silent, 0 det | 2.735 / 1.533 / 0.377 / 0.445 (0.135) |
| sym firstmsg only (same binary) | 7 / 13 / 424242 | 5.242 / 5.310 / 5.248 | 5.267 | 2.61 | 7.71 | 24/24 | 2.735 / 1.684 / 0.390 / 0.457 (0.154) |
| sym combined_bt (same binary, flags off) | 7 / 13 / 424242 | 5.608 / 5.508 / 5.630 | 5.582 | 2.76 | 7.50 | 24/24 | 2.802 / 1.739 / 0.476 / 0.566 (0.326) |
| asym stacked | 31337 / 2718 / 555 (fresh) | 3.293 / 3.328 / 3.307 | **3.309** | **1.63** | 4.33 | 24/24, 0 silent, 0 det | 2.706 / 0.550 / 0.028 / 0.025 (0.005) |
| asym stacked | 7 / 13 / 424242 | 3.315 / 3.311 / 3.311 | 3.312 | 1.63 | 4.58 | 24/24 | 2.703 / 0.551 / 0.028 / 0.031 (0.007) |
| asym firstmsg only (same binary) | 7 / 13 / 424242 | 3.324 / 3.316 / 3.320 | 3.320 | 1.64 | 4.58 | 24/24 | 2.703 / 0.554 / 0.032 / 0.032 (0.008) |
| asym combined_bt (same binary, flags off) | 7 / 13 / 424242 | 3.590 / 3.581 / 3.619 | 3.597 | 1.77 | 5.46 | 24/24 | 2.791 / 0.688 / 0.066 / 0.052 (0.030) |

- **Symmetric:** 5.567 -> **5.07 KB (-0.49 KB, -8.9%)**, from 2.76x to 2.51x LB, at the same
  round count (7.4-7.8).
- **Asymmetric:** 3.590 -> **3.31 KB (-7.8%)**, from 1.77x to 1.63x LB, with about 1 round fewer.
  Almost all of this saving is firstmsg's. r1clip and pool add only -0.011 KB at k=4 (see
  "Stacking").
- **Reproduction:** with the new flags off, the merged binary reproduces combined_bt field for
  field on seed 1 (106 shared keys) and on the final seeds. With only firstmsg's flags it
  reproduces firstmsg field for field on seed 1; only the duplicated `variant3` label differs.

Not verified or not adopted:
- **NOT VERIFIED:** builder seed-1/7/13/424242 claims at riskier points. firstmsg sym k=4 ratio 5.5
  at 5.19 KB was seed luck: it gave 5.30 KB on fresh seed 31337, and 115/128 in the small-scale
  stress test. firstmsg asym k=4 ratio 4.5 at 3.26 KB sits on the cliff: ratio 4.25 gives 0/8 on
  seed 1.
- **NEGATIVE, verdict by code inspection, no independent rerun:** r1sw (joint Slepian-Wolf coding of
  r1). Its best was 1.92 KB undoped and 1.745 KB with 90% of rows doped, against 1.741 KB for the
  plain coder.
- **NEGATIVE:** later_2s, later_pq=1/3, the receiver-side SW model for later residuals, sw_q=4,
  k=3, and k>=6. Details are in the per-lever sections.

## Per lever

### firstmsg: first message closer to entropy, plus k=4 (`twoway/archive/firstmsg/`)

**Mechanism.**

(b) k=4 at a higher ratio is the main lever:
- Per-counter entropy depends only on the load k(dA+dB)/l. At k=4, ratio 6.0 the load is 0.67 per
  counter, or 1.71 bits. At k=5, ratio 5.0 it is 1.0 per counter, or 2.02 bits.
- So l grows 20%, but the first message grows only about 1%.
- Every later message is cheaper, because the sketch is lighter and each element touches only 4
  counters. Bob's first decode also hallucinates less, so S_A suspects fall from about 45 to
  about 21 and verification falls from 0.31 to 0.15 KB.

(a) The SW code:
- Per-plane LDPC profiles for plane 2 (`sw_dv2=4 sw_f2b=0.2 sw_fhb=0`) and re-tuned margins
  (`sw_alpha=1.06`).
- `sw_bp=2`: before decoding plane 2, Bob runs element-level BP over his own candidates on
  y mod 4. Its row marginals become priors for bit 2 of M1_A. This lowers plane 2's
  cross-entropy by 26% (sym, k=4) and 48% (asym), so Alice's public syndrome rate is cut from
  alpha2 = 1.5 to 1.0 (sym) or 0.8 (asym).

**What worked** (verified means, new vs combined_bt):

| message | sym | asym |
|---|---|---|
| first | 2.728 vs 2.800 | 2.706 vs 2.791 |
| r1 | 1.694 vs 1.744 | 0.555 vs 0.687 |
| later residuals | 0.707 vs 0.716 | 0.055 vs 0.084 |
| verification | 0.145 vs 0.306 | 0.004 vs 0.029 |

The first message is now 6.4% above H(y mod 8) = 2.571 KB, down from 10.9%.

**What failed, and why:**
- **Plane-1 priors** gain only 0.3-2.3%, because parity carries almost no element-level evidence.
- **sw_q=4** goes 0/4: the bt decoder cannot recover the sign of the |y| = 2 rows.
- **k=3** falls into a hallucination equilibrium: 0/8 at ratio 7.0, and it needs ratio 9.0 at
  12 rounds.
- **k=4 at ratio <= 5** is stuck at about 280 false commits per side.
- **k=6 and k=7** carry a higher load per counter, so the first message plus r1 already cost more
  than at k=5.
- **Degree-4 base profiles** need about 14 NACKs.

**Verifier concerns:**
- None on leakage. sw_bp uses only Bob's own set, the public matrix, the public mu_a and dB/|B|,
  and y mod 4, which he holds.
- Inherited accounting detail: plane-2 NACK increments reuse the plane-1 dv. The bits are still
  counted.
- **Robustness is slightly worse than combined_bt.** The chosen sym point scored 126/128 at small
  scale (2 detected, 0 silent), against 128/128 for combined_bt. Ratio 6.0 is one step above the
  k=4 cliff (5/8 at ratio 5.0 on seed 1).

### r1clip: Alice does not need Bob's noise (`twoway/archive/r1sw/`)

**Mechanism.**
- Bob's undecoded uniques are exactly the ones masked by Alice's -1s. So in round 0, rows with
  r1 in {1,2,3} carry only Bob noise: about 150 of 10000 rows at k=5, and about 175-190 of 12000
  at k=4 symmetric.
- Bob sends those rows as 0, plus a 16-bit sum of the clipped part U.
- Alice decodes a received 0 as ambiguous: her view is in {0,7,6,5}. This applies to the BP
  cyclic check, the bt log-sum likelihood and the dfs deficit.
- She then sends r2 - U. Bob adds U back, so he always holds the exact residual, and the S_A
  check is unchanged.

**What worked:** -0.147 KB sym and -0.093 KB asym at k=5, with identical rounds and 48/48 success.
r1 goes 1.744 -> 1.612 sym and 0.687 -> 0.611 asym, and r2 is slightly cheaper.

**What failed:**
- **r1sw, a joint SW code of r1's bit planes decoded with Alice's set-BP, never beats the plain
  coder.**
  - The genie bound is H(r1 | A) <= 1.56 KB, so the real slack was at most about 0.2 KB, not the
    1.0-1.3 KB the round-1 report estimated.
  - Alice's set-BP also sits at its own threshold, so the turbo loop never opens: TP = 0 without
    doping.
- **r1clip=2** (also merging {-2,-3,-4}) hurts: 5.67 vs 5.44 KB, because it removes Alice's own
  information.
- **r1clip=3** is identical to r1clip=1.

**Verifier concerns:** none that change the numbers.
- Alice's noise mass and her zero-residual test use the exact residual in the simulation. Both are
  reproducible from counted bits, except when S_A + U wraps mod 8 on a clipped row, which needs at
  least 5 commits on that row.
- Ratio cliff is unchanged: sym 4.5 still fails for both, 7/8 and 7/8.
- Small-scale stress shows identical failure counts with and without clipping.
- Alice's first decode is about 1.6x slower.

### later: compact the tail, cut rounds (`twoway/archive/later/`)

**Mechanism.**
- **later_pool=1.** A queried suspect is S_A-covered, so if it lies in A it is in A_cov, the
  elements whose k rows Alice's own commits cover (about 2050 vs 101000). Hashes sized for that
  pool save about 5.6 bits per suspect, and "no" stays exact.
- **later_pq=2.** Short-hash (~17-bit) pre-queries of deferred floating candidates; an exact "no"
  certifies the candidate early.

**What worked:**
- Pool: -0.024 KB sym and -0.003 KB asym. The sign is the same on every seed, and all of it is in
  verification (0.306 -> 0.282).
- pq2: -0.2 rounds for about +0.018 KB.
- With combined_bt's existing `sw_alpha=1.12`: 6.00 rounds at 5.576 KB.

**What failed:**
- **A receiver-side SW model of later residuals** only ties the context coder (r2 cross-entropy
  3.81-4.46 vs 3.86-4.31 kbit) before any SW margin is paid. Bob's confident beliefs are already
  in r1. (No result file is kept for these figures; `later/runs/diag.sh` and
  `later/runs/diag_cal.sh` can recompute them.)
- **Two-stage hashes** add suspects (46.6 -> 71) and +0.38 rounds.
- **Full-length pre-queries** cost +0.13 KB: about 70% of the candidates are mirrors of Alice's
  ghosts.
- **later_end** never fires.
- **Folds** do not fit, because Bob needs exact full-length S_A.
- **The end-game answer round** stays in about 80% of runs.

**Verifier concerns:** only conservative accounting. The 5-bit pool announcement is charged on
every Alice message, and later_end has no effect because it never fires. The verdict is that the
tail is near its floor in this protocol.

## Stacking

The three levers touch different messages: first message (firstmsg), r1 and r2 (r1clip), and
verification hashes (pool). Their code regions are also disjoint: `sw_first_message`, the round-0
residual and decoder views, and Alice's answer step.

The merge is mechanical: a 3-way textual merge of each lever's source (`firstmsg/sim.cpp`,
`r1sw/sim.cpp`, `later/sim.cpp`) onto `combined_bt/sim.cpp`, with
"keep both" in every conflict. Two fixes are needed by hand:
1. One closing brace lost between the r1sw block and the `later_diag` block in the protocol loop.
2. The accumulator `y_sw`, which is used by both r1sw (r1sw KB) and later (SW message count). The
   later one is renamed to `y_swmsg`.

The result is `round3/sim.cpp`, built with the usual command.

**Symmetric: they stack.** Seed-1 smoke test (`round3/runs/smoke.jsonl`):

| config | KB |
|---|---|
| firstmsg | 5.266 |
| + r1clip | 5.117 (-0.149) |
| + pool | 5.102 (-0.015) |

On fresh seeds the stacked config gives 5.074 KB, against firstmsg's verified 5.273: -0.20 KB.
That is more than r1clip plus pool gave at k=5 (-0.17).
- r1clip saves slightly more at k=4: r1 1.684 -> 1.533 KB, with 160-190 clipped rows.
- It also makes verification a little cheaper: 0.154 -> 0.135 KB on the final seeds.

**Asymmetric: they barely stack** (3.320 -> 3.309 KB). At k=4, ratio 5.5 Bob decodes nearly all of
his 2000 uniques in his first decode: 0.2-1.6 suspects, and only about 3-4 clipped rows. So there
is almost no Bob noise left in r1 to clip and almost nothing to verify. firstmsg's lower load
already removed the redundancy that r1clip and pool target.

**Recipe.** Build (from inside `round3/runs/`):

    g++ -O3 -march=native -std=c++17 -o sim ../sim.cpp -lpthread

Symmetric (2.51x LB):

    ./sim n=100000 dA=1000 dB=1000 k=4 ratio=6.0 trials=8 matrix=uniform ctx=1 first=sw sethash=1 \
      sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 \
      sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 \
      sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1

Asymmetric (1.63x LB): the same command with `dA=200 dB=2000 ratio=5.5 sw_alpha2=0.8
max_rounds=40`.

For fewer rounds, `later_pq=2` and a higher `sw_alpha` are the known knobs. On the k=5 stack they
cost about +0.01-0.03 KB for -1.4 rounds. They are untested on the k=4 stack.

**Expected vs measured.**
- Symmetric: the additive estimate from verified deltas is about 5.273 - 0.13 - 0.01 - 0.01
  ≈ 5.12 KB. Measured: 5.074 (fresh seeds) and 5.090 (final seeds).
- Asymmetric: the additive estimate of about 3.22 KB was wrong, for the masking reason above.
  Measured: 3.309-3.312 KB.

**Still open for the stacked config:**
- No adversarial verifier pass.
- No small-scale stress (128 instances). firstmsg's own point scored 126/128 and r1clip did not
  change failure counts, so 125-127/128 is the expectation.
- Run time is about 11-13 s per symmetric instance, against about 8 s for firstmsg alone.

## Remaining gap at the stacked symmetric point (fresh seeds, 5.074 KB, LB 2.02 KB)

| part | KB | share | reference point / comment |
|---|---|---|---|
| first message (SW, 3 planes, k=4, l=12000) | 2.727 | 54% | H(y mod 8) = 2.571, 2.525 with Bob-side priors. About 0.08 is plane 0 sent raw (H0 = 0.949 bits/counter). About 0.08 is plane-1 finite-length margin and NACKs. |
| r1 (clipped) | 1.533 | 30% | At k=5 the genie bound H(r1 or clip(r1) \| A) is about 1.5 KB minus Alice's posterior entropy, so r1 is within about 0.1-0.2 KB of it. r1sw showed no codec reaches it. Not re-measured at k=4. |
| r2 | 0.385 | 8% | Per-row coding floor; the receiver model only ties. |
| later residuals + zero message | ~0.29 | 6% | |
| S_A verification + overflow lists | 0.124 | 2% | About 20 suspects x about 50 bits |
| set hash | 0.016 | 0% | |

The structural gap is that the first message alone is 1.35x LB. It is a full-length sketch whose
entropy, 2.57 KB at the lowest working load, already exceeds the 2.02 KB bound. r1 then re-sends
about 1.5 KB of information that Alice already "has" in principle but cannot extract by BP. In
the symmetric case, only a lower working load per counter (a better decoder or graph) moves
both terms at once.

## Next 3 steps

1. **Re-tune the ratio on the stacked binary, on seed 1, and gate every candidate on small-scale
   stress.**
   - Clipping removes Bob noise and verification is now cheap. So the cost curve near the k=4
     cliff has changed, and the optimum may move down. Candidates: sym ratio 5.75, asym ratio
     4.75-5.0.
   - At lower ratios Bob leaves more uniques, so r1clip should help more there. In asym it is
     currently idle.
   - Add `later_pq=2` and `sw_alpha` 1.08-1.12 if rounds matter.
   - Then run an adversarial verifier plus 128-instance stress on the chosen point.
2. **Lower the working load through the graph.** Options, in order:
   - irregular per-element degree (a k=4/5 mix; the k optimum is flat);
   - re-tuning the bt decoder parameters for k=4 (never done);
   - a plane-0 syndrome code (at most about 0.05 KB).

   The first message is 54% of bytes and 0.16 KB above its entropy. Its entropy only falls with
   load, and each step down in load has so far also cut r1 and verification.
3. **Certify robustness at paper scale.** All results are at 24 instances per point, and sym 6.0
   is one ratio step from the k=4 cliff. Run the stacked config at n = 1M and in a 1000-instance
   small-scale batch before quoting failure rates.
   - Retire the inherited conventions in a final accounting pass: known dA/dB, averages over
     successful runs only, emulated hashes.
   - Report the cost of a retry after a detected failure.

## Files

- Lever folders: `twoway/archive/firstmsg/`, `twoway/archive/r1sw/`, `twoway/archive/later/`. Each
  has its notes (`firstmsg/NOTES.md`, `r1sw/NOTES.md`, `later/NOTES.md`), its evaluation runs in
  `<lever>/runs/results.jsonl` and the verifier re-runs on seeds 31337 / 2718 / 555 in
  `<lever>/verify/results.jsonl`.
- Stacking, in `twoway/archive/round3/`:
  - code: `round3/sim.cpp` (merged source);
  - runners: `round3/runs/smoke.sh` (seed-1 reproduction and stacking check),
    `round3/runs/final.sh` (stacked runs on seeds 7 / 13 / 424242 and 31337 / 2718 / 555, plus
    combined_bt and firstmsg from the same binary);
  - results: `round3/runs/smoke.jsonl`, `round3/runs/final.jsonl`;
  - tools: `round3/summ.py` (per-seed rows and seed means of a result file), `round3/cmp.py`
    (field-for-field compare of the smoke rows). From inside `round3/runs/`:
    `python ../summ.py final.jsonl` and `python ../cmp.py smoke.jsonl`.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the progress log of the finals and their printed summary (both not kept;
  `round3/summ.py` prints the summary again).

## Files behind the numbers

Paths are relative to `twoway/archive/`.

- **Bottom-line lever table** (verified KB, seeds 31337 / 2718 / 555): combined_bt reference in
  `combined_bt/verify/results.jsonl` (`combined_bt/verify/verify.sh`); firstmsg in
  `firstmsg/verify/results.jsonl` (`firstmsg/verify/verify.sh`, means by
  `firstmsg/verify/summ.py`); r1clip in `r1sw/verify/results.jsonl` (`r1sw/verify/verify.sh`,
  `r1sw/verify/summ.py`); later_pool and pool + pq2 + sw_alpha=1.12 in `later/verify/results.jsonl`
  (`later/verify/verify.sh`, `later/verify/check.py`). Each lever's verifier also re-ran the
  combined_bt reference, so the same reference rows are in its file.
- **Stacked configuration table**: `round3/runs/final.jsonl`, written by `round3/runs/final.sh`;
  `round3/summ.py` prints the per-seed rows and means.
- **firstmsg "What worked" table** (verified means): `firstmsg/verify/results.jsonl`.
- **Stacking table** (seed-1 smoke test) and the reproduction checks: `round3/runs/smoke.jsonl`,
  written by `round3/runs/smoke.sh`; compared with `round3/cmp.py`.
- **Remaining-gap table**: the sym stacked rows on the fresh seeds in `round3/runs/final.jsonl`.
  The entropy reference H(y mod 8) = 2.571 KB has no result file; `firstmsg/ent.py` computes it.
