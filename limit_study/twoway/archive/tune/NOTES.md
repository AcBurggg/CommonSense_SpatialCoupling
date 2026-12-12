# tune: re-tuning the operating point on the round-3 stacked binary

*Layout (2026-11-23): the notes and the tools (`cmp.py`, `group.py`, `summ.py`) are in this folder, scripts and result files in `runs/`, and the verifier's re-runs in `verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

This lever has no source of its own. Its copy of the source was byte-identical to
`../round3/sim.cpp` and is not kept; the scripts here build `../round3/sim.cpp`. No code change was needed: every knob
in this lever (ratio, k, SW margins, bt margins, later_pq, sa_float) already exists. Nothing outside
this directory was modified.

## Bottom line

- **Asymmetric: a real gain.** Ratio 5.5 -> 5.25 (plus sw_alpha2 0.8 -> 0.85) gives
  **3.236 KB = 1.59x LB in 4.33 rounds**, against round3's 3.312 KB in 4.58 rounds on the same seeds.
  That is -0.076 KB (-2.3%), and the binary wins on every seed (-0.080 / -0.064 / -0.084). It passes
  the small-scale stress at 128/128 with 0 silent errors, and it already meets the <= 6 rounds target.
- **Symmetric: no byte gain. Seed 1 misled.** On seed 1 (24 trials) ratio 6.25 beat 6.0 by 0.037 KB.
  On the evaluation seeds it is +0.040 KB (5.130 vs 5.090; per seed +0.109 / -0.010 / +0.021).
  Pooled over 48 instances the two ratios are equal within noise. The cost curve is flat between
  6.0 and 6.25. **round3's ratio 6.0 is still the fewest-bytes symmetric point.** Ratio 6.25 costs
  the same bytes (+0.8%) but has **1.3 fewer rounds** (6.46 vs 7.79) and **128/128 in stress**,
  against 126/128 for 6.0.
- **Symmetric with <= 6 rounds:** ratio 6.25 with `sa_float=0 sw_alpha=1.09 sw_alpha2=1.05` gives
  **5.364 KB = 2.66x LB in 5.96 rounds** (6.00 / 5.88 / 6.00). That is +0.27 KB (+5.4%) over round3
  for -1.83 rounds. It passes stress at 128/128 with 0 silent errors.
- **Negative results:**
  - **bt_margin / bt_margin_first are inert.** Any value in [2, 8] gives identical output, and 0.5
    changes about 0.1 commits per run.
  - **k=3 and k=5 lose to k=4 at their own optima.**
  - **later_pq=2 costs more at k=4 than it did at k=5:** +0.06 KB for -0.25 rounds.
  - **The SW margins from round3 are already within about 0.01 KB of the per-plane optimum.**

LB = 2.02 KB (sym) and 2.03 KB (asym). KB = avg_first_all_KB + avg_r1_KB + avg_rest_KB, averaged
over successful trials, as in round3.

## Reproduction (new binary, round3 commands, same seeds)

`repro.sh` and `cmp.py` run round3's best commands from `/tmp/cs/tune/sim` and compare against
`../round3/runs/final.jsonl`. They agree on **all 176 shared output fields (avg_secs excluded), with
0 differences** for every row checked:
- sym_combo on seeds 7, 13 and 424242;
- asy_combo on seeds 7, 13 and 424242;
- the firstmsg-only config (`sym_fm`, r1clip=0 later_pool=0) on seed 7.

So 7 rows over 3 configs. The rows `repro.sh` wrote (repro.jsonl) are not kept: they are
field-for-field equal to the kept rows of `../round3/runs/final.jsonl`, and `repro.sh` remakes
them. WSL restarted once during the work. The binary was rebuilt from the same
source, and all later rows come from the rebuilt binary.

A useful structural fact, read from the code (`sw_first_message`, used at line ~2510): **the
first message is separable from the rest of the protocol.** The SW code uses its own RNG stream,
and Bob ends it holding y mod 8 exactly. So every later message, the decode and success depend only
on (k, ratio, decoder/protocol knobs), and the SW margins change only first-message bits and NACK
rounds. The planes are also separable: plane 1 depends on sw_alpha, plane 2 on sw_alpha2. I
therefore tuned the SW margins with `sw_only=1` at 64 trials per cell (the grid scripts and their
output sw.jsonl are not kept; the table is in "SW margins" below). The finals confirm the separability: r1, r2 and later are identical across SW
settings at the same ratio.

## Final results (seeds 7 / 13 / 424242, 8 trials each, 24 instances per row)

| case | config | KB per seed | mean KB | x LB | rounds per seed | mean rounds | ok | first | r1 | r2 | later | verify | suspects | SW msgs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sym | **round3** (k=4 r=6.0, a 1.06 / 1.0) | 5.043 / 5.150 / 5.077 | **5.090** | 2.52 | 8.38 / 7.75 / 7.25 | 7.79 | 24/24 | 2.735 | 1.533 | 0.377 | 0.309 | 0.135 | 21.2 | 0.67 |
| sym | r=6.25 (seed-1 "bytes" pick) | 5.152 / 5.140 / 5.098 | 5.130 | 2.54 | 6.38 / 6.62 / 6.38 | **6.46** | 24/24 | 2.794 | 1.564 | 0.378 | 0.262 | 0.132 | 20.7 | 0.08 |
| sym | r=6.25 + pq2 + end, a 1.09 / 1.05 | 5.268 / 5.253 / 5.217 | 5.246 | 2.60 | 6.25 / 6.25 / 6.38 | 6.29 | 24/24 | 2.830 | 1.564 | 0.378 | 0.262 | 0.212 | 17.6 | 0.00 |
| sym | **r=6.25 + sa_float=0, a 1.09 / 1.05 (<= 6 rounds)** | 5.363 / 5.386 / 5.342 | **5.364** | 2.66 | 6.00 / 5.88 / 6.00 | **5.96** | 24/24 | 2.830 | 1.564 | 0.378 | 0.179 | 0.413 | 63.5 | 0.00 |
| asym | **round3** (k=4 r=5.5, a 1.06 / 0.8) | 3.315 / 3.311 / 3.311 | **3.312** | 1.63 | 4.62 / 4.62 / 4.50 | 4.58 | 24/24 | 2.703 | 0.551 | 0.028 | 0.023 | 0.007 | 1.0 | 0.83 |
| asym | r=5.25, a 1.06 / 0.8 (ratio only) | 3.243 / 3.239 / 3.229 | 3.237 | 1.59 | 4.88 / 4.50 / 4.88 | 4.75 | 24/24 | 2.628 | 0.543 | 0.033 | 0.024 | 0.009 | 1.3 | 1.00 |
| asym | **r=5.25, a 1.06 / 0.85 (fewest bytes, <= 6 rounds)** | 3.235 / 3.247 / 3.227 | **3.236** | **1.59** | 4.12 / 4.50 / 4.38 | **4.33** | 24/24 | 2.628 | 0.543 | 0.033 | 0.024 | 0.009 | 1.3 | 0.58 |

Notes on the table:
- 0 silent errors and 0 detected failures in every row.
- "later" means every residual after r2, plus the zero message and the set hash. "verify" is
  `b_verify_KB`. The breakdown columns sum to the total.
- Paired differences against round3, per seed (7 / 13 / 424242):
  - sym r=6.25: +0.109 / -0.010 / +0.021;
  - sym <= 6 rounds: +0.320 / +0.236 / +0.265;
  - asym fewest bytes: -0.080 / -0.064 / -0.084.

## Small-scale stress (n=20000; seeds 5 and 6, 64 trials each, so 2 x 64 = 128 instances)

| case | config | seed 5 | seed 6 | total | silent | detected |
|---|---|---|---|---|---|---|
| sym (dA=dB=200) | round3, r=6.0 | 63/64 | 63/64 | **126/128** (reproduces round3's figure) | 0 | 2 |
| sym | r=6.25, round3 margins | 64/64 | 64/64 | **128/128** | 0 | 0 |
| sym | r=6.25 + sa_float=0, a 1.09 / 1.05 (<= 6 rounds point) | 64/64 | 64/64 | **128/128** | 0 | 0 |
| asym (dA=40, dB=400, max_rounds 40) | round3, r=5.5 | 64/64 | 64/64 | 128/128 | 0 | 0 |
| asym | r=5.25, a 1.06 / 0.8 | 64/64 | 64/64 | 128/128 | 0 | 0 |
| asym | r=5.25, a 1.06 / 0.85 (chosen) | 64/64 | 64/64 | **128/128** | 0 | 0 |

Every chosen point is at least as reliable as round3's 126/128, with 0 silent errors.

## Tuning on seed 1 (`seed1_tuning.jsonl`; the SW-only grids were in sw.jsonl, not kept)

### Ratio and k (8 trials unless marked t24; round3 margins)

| case | k | ratio | ok | rounds | KB | first | r1 | r2 | later | verify | suspects | clipped rows |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sym | 4 | 5.5 | 8/8 | 10.00 | 5.423 | 2.599 | 1.464 | 0.436 | 0.605 | 0.319 | 49 | 215 |
| sym | 4 | 5.75 (t24) | 24/24 | 8.25 | 5.159 | 2.667 | 1.499 | 0.400 | 0.388 | 0.205 | 32 | 187 |
| sym | 4 | 6.0 (t24) | 24/24 | 7.29 | 5.124 | 2.728 | 1.531 | 0.398 | 0.317 | 0.150 | 24 | 183 |
| sym | 4 | 6.125 (t24) | 24/24 | 6.71 | 5.103 | 2.758 | 1.546 | 0.385 | 0.288 | 0.126 | 20 | 173 |
| sym | 4 | **6.25 (t24)** | 24/24 | 6.83 | **5.087** | 2.802 | 1.564 | 0.368 | 0.233 | 0.120 | 19 | 157 |
| sym | 4 | 6.375 (t24) | 24/24 | 7.04 | 5.130 | 2.845 | 1.578 | 0.359 | 0.222 | 0.126 | 20 | 156 |
| sym | 4 | 6.5 (t24) | 24/24 | 6.79 | 5.189 | 2.869 | 1.593 | 0.361 | 0.238 | 0.128 | 20 | 142 |
| sym | 4 | 6.75 | 8/8 | 6.50 | 5.208 | 2.933 | 1.624 | 0.333 | 0.192 | 0.126 | 20 | 123 |
| sym | 4 | 7.0 | 8/8 | 7.38 | 5.268 | 3.029 | 1.654 | 0.306 | 0.152 | 0.127 | 20 | 116 |
| sym | 5 | 4.5 | **7/8** | 8.14 | 5.926 | 2.500 | 1.523 | 0.549 | 0.775 | 0.579 | 110 | 176 |
| sym | 5 | 5.0 | 8/8 | 6.25 | 5.298 | 2.672 | 1.611 | 0.483 | 0.245 | 0.287 | 44 | 149 |
| sym | 5 | 5.5 | 8/8 | 6.38 | 5.512 | 2.836 | 1.691 | 0.457 | 0.228 | 0.300 | 47 | 142 |
| sym | 3 | 8.0 | **4/8** | 11.50 | 5.243 | 3.040 | 1.432 | 0.266 | 0.447 | 0.058 | 13 | 144 |
| sym | 3 | 9.0 | **7/8** | 10.43 | 5.396 | 3.301 | 1.504 | 0.246 | 0.304 | 0.041 | 6 | 104 |
| asym | 4 | 4.5 | 8/8 | 8.25 | 3.165 | 2.426 | 0.507 | 0.109 | 0.061 | 0.062 | 10 | 115 |
| asym | 4 | 4.75 | 8/8 | 7.62 | 3.371 | 2.492 | 0.517 | 0.163 | 0.087 | 0.112 | 18 | 184 |
| asym | 4 | 5.0 (t24) | 24/24 | 7.58 | 3.431 | 2.578 | 0.529 | 0.135 | 0.109 | 0.080 | 13 | 136 |
| asym | 4 | 5.125 (t24) | 24/24 | 6.08 | 3.241 | 2.605 | 0.539 | 0.044 | 0.034 | 0.019 | 3.0 | 15 |
| asym | 4 | **5.25 (t24)** | 24/24 | 4.67 | **3.230** | 2.623 | 0.543 | 0.031 | 0.026 | 0.007 | 1.0 | 5 |
| asym | 4 | 5.375 (t24) | 24/24 | 4.71 | 3.276 | 2.658 | 0.547 | 0.033 | 0.028 | 0.010 | 1.4 | 4.5 |
| asym | 4 | 5.5 (t24) | 24/24 | 4.08 | 3.296 | 2.699 | 0.551 | 0.023 | 0.020 | 0.003 | 0.3 | 3.5 |
| asym | 5 | 4.0 / 4.5 / 5.0 | 8/8 | 7.88 / 6.62 / 4.25 | 3.427 / 3.375 / 3.475 | | | | | | 27 / 5 / 0.2 | |
| asym | 3 | 6.0 / 7.0 | **7/8 / 7/8** | 12.0 / 7.14 | 3.715 / 3.488 | | | | | | | |

The k=5 rows use the k=5 plane-1 profile from firstmsg (f2=0.45, fh=0.05, dmax=20) with
alpha2 = 1.2 (sym) or 1.0 (asym). The k=3 rows use the k=4 profile.

**Mechanisms.**
- **Symmetric, k=4.** Raising the ratio trades the first message (+0.03 KB per 0.125 ratio step)
  and r1 (+0.015) against the tail.
  - From 5.5 to 6.25, later residuals and verification fall fast: Bob's first decode hallucinates
    less, there are fewer S_A suspects, and fewer rounds are needed.
  - Above about 6.25 the tail is at its floor (about 20 suspects, verification about 0.125 KB), and
    the first message dominates.
  - The minimum is flat, 6.0-6.25 within ±0.04 KB. That is about the seed-to-seed spread of the
    tail, which is why seed 1's 6.25 pick did not transfer.
  - **Rounds do fall reliably with ratio:** 7.8 -> 6.5 between 6.0 and 6.25 on the eval seeds, and
    8.25 -> 6.8 on seed 1. The tail needs one ping-pong fewer.
- **Asymmetric, k=4: a sharp phase transition near ratio 5.125-5.25 in Bob's first decode.**
  - Above it, Bob decodes essentially all 2000 uniques at once: about 5 clipped rows and about 1
    suspect, so r2, later and verification together are about 0.06 KB.
  - At 5.0 and 4.75 his first decode is incomplete: 130-180 clipped rows, 13-18 suspects and 3
    extra rounds, and the tail costs about 0.3 KB, more than the first message saves.
  - At 4.5 the first message is cheap enough (2.43 KB) to win again on seed 1 (3.165 KB), but that
    point sits next to firstmsg's measured cliff (4.25 gives 0/8). It was not adopted.
  - 5.25 is the lowest ratio above the transition. It keeps round3's clean tail and saves 0.07 KB
    of first message.
- **r1clip does start to work in asym below the transition** (115-184 clipped rows). But at those
  ratios the tail costs more than clipping saves.
- **k=5:** at ratio 5.0 the first message plus r1 come to 4.28 KB, slightly *below* k=4 at 6.25
  (4.36). k=5 loses in the tail instead:
  - r2 is 0.483 vs 0.368 KB, because a heavier load per counter makes the residual costlier;
  - verification is 0.287 vs 0.127 KB, with 44 vs 20 suspects, because Bob's first decode
    hallucinates more.

  Net +0.2 KB sym. In asym, k=5's best (4.5) is +0.15 KB over k=4 at 5.25.
- **k=3:** detected failures at every tested ratio (4/8 at 8.0, 7/8 at 9.0 and 7/8 asym). This is
  the hallucination equilibrium firstmsg reported. r1clip does not cure it.

### bt margins (seed 1, sym r=6.25 and asym r=5.25, 8 trials)

| setting | sym KB / rounds | asym KB / rounds |
|---|---|---|
| default (bt_margin 3, first = 3) | 5.079 / 6.50 | 3.227 / 4.75 |
| bt_margin 2, 4, 8; bt_margin_first 2, 4.5, 8 | **identical output** | **identical output** |
| bt_margin 0.5 or bt_margin_first 0.5 | 5.086 / 6.62 | identical |

**Mechanism.**
- The margin filters committed elements whose reverse gain (best flip or compensating swap) is
  below the margin.
- Under the mod-8 aliased-Poisson likelihood, after local search, essentially no committed element
  has a reverse gain between 0.5 and 8 nats. The counter avg_bt_filtered is 22.0 per run at every
  margin in [2, 8] and 22.1 at 0.5. Flipping an element moves 4 rows by ±1, so the gain is either
  about 0 (a genuine tie) or several nats.
- The only effect of 0.5 is in each party's first decode (bt_margin_first=0.5 is identical to
  bt_margin=0.5), and it is slightly harmful.
- So the bt margins are not a lever at these points.

### SW margins (seed 1, `sw_only=1`, 64 trials per cell; the grid file sw.jsonl is not kept, this table is its transcription)

First message (KB) / NACK messages per run (= 2 x increments). Pairs are (sw_alpha, sw_alpha2):

| point | (1.05, sym 0.95 / asym 0.7) | (1.06, 1.0 / 0.75) | (1.07, 1.05 / 0.8) | (1.08, 1.1 / 0.85) | (1.09, 1.15 / 0.9) | (1.10, 1.2 / 1.0) | (1.12, 1.3 / 1.1) | (1.15, 1.4 / 1.2) |
|---|---|---|---|---|---|---|---|---|
| sym 6.0 | 2.726 / 1.09 | **2.725 / 0.22** | 2.745 / 0.31 | 2.763 / 0.28 | 2.776 / 0.06 | 2.797 / 0.19 | 2.834 / 0.22 | 2.878 / 0.09 |
| sym 6.25 | 2.803 / 1.25 | **2.804 / 0.50** | 2.814 / 0.19 | 2.833 / 0.19 | 2.846 / 0.00 | 2.868 / 0.16 | 2.901 / 0.00 | 2.947 / 0.00 |
| asym 5.25 | 2.635 / 2.50 | 2.634 / 1.62 | **2.629 / 0.56** | 2.639 / 0.22 | 2.653 / 0.03 | 2.680 / 0.09 | 2.714 / 0.03 | 2.759 / 0.00 |
| asym 5.5 | 2.688 / 1.28 | 2.688 / 0.53 | 2.697 / 0.16 | 2.719 / 0.34 | 2.736 / 0.34 | 2.760 / 0.28 | 2.793 / 0.19 | 2.834 / 0.00 |

Reading the per-plane columns of the same runs:
- **Plane 1 (sw_alpha):** 1.06 is the bytes optimum at every point. 1.09 or more removes plane-1
  NACKs at about +0.02 KB.
- **Plane 2 (sw_alpha2):**
  - sym: 1.0 is about optimal, and 1.05 removes its NACKs for +0.007 KB.
  - asym 5.25: 0.85 gives the same bytes as 0.8 (0.144 vs 0.145 KB) with 0.03 instead of
    0.23 increments, so it was adopted.
- **sw_inc** 0.02 / 0.05, against 0.03: ±0.005 KB, no consistent sign. Kept at 0.03.

So round3's SW margins carried over almost unchanged. The only changes are asym alpha2 0.85 (worth
-0.2 rounds on the eval seeds) and (1.09, 1.05) for the rounds point.

### Rounds frontier (seed 1, 8 trials)

| case | config | KB | rounds |
|---|---|---|---|
| sym | r=6.25 base | 5.079 | 6.50 |
| sym | r=6.0 / 6.25 / 6.5 + later_pq=2 + later_end | 5.189 / 5.139 / 5.214 | 6.88 / 6.25 / 6.75 |
| sym | same + a 1.09 / 1.05 | 5.221 / 5.177 / 5.246 | 6.62 / 6.25 / 6.50 |
| sym | r=6.25 + pq2 + a 1.12 / 1.3 | 5.248 | 6.25 |
| sym | r=6.75 + pq2 + a 1.09 / 1.05 | 5.288 | 6.25 |
| sym | r=6.25 + later_pq=1 (full pre-queries) + a 1.09 / 1.05 | 5.337 | 5.75 |
| sym | r=6.25 + sa_float=0 | 5.251 | 5.62 |
| sym | r=6.0 / 6.25 / 6.5 + sa_float=0 + a 1.09 / 1.05 | 5.319 / **5.289** / 5.334 | 5.88 / **5.62** / 5.75 |
| asym | r=5.25 base / + pq2 / + pq2 a 1.08 / 0.9 | 3.227 / 3.227 / 3.241 | 4.75 / 4.75 / 3.75 |
| asym | r=5.5 + pq2 / + pq2 a 1.08 / 0.9 | 3.291 / 3.338 | 3.75 / 4.25 |

Mechanisms:
- **`later_pq=2` at k=4 costs +0.06 KB, not k=5's +0.014**, for -0.25 rounds. At k=4, ratio 6.25,
  verification rises 0.127 -> 0.186 KB. The pre-queries hit mostly mirrors of Alice's ghosts, as
  `later/` found, and at k=4 there are proportionally more deferred candidates.
- **pq2 alone cannot reach 6 rounds.** The remaining rounds are the B0 A0 B1 A1 B2 ping-pong plus
  the answer round.
- **Turning deferral off (`sa_float=0`) removes about one decode round.** The price is roughly
  3x the suspects (20 -> 60) and +0.25-0.28 KB of verification. It is still cheaper than
  full-length pre-queries (pq1).
- **At the <= 6 rounds point every SW NACK must also go:** a 1.09 / 1.05 gives 0.00 SW messages on
  all 24 eval instances.

Eval-seed frontier, symmetric:

| KB | rounds | point |
|---|---|---|
| 5.090 | 7.79 | round3 |
| 5.130 | 6.46 | r=6.25 |
| 5.246 | 6.29 | + pq2 |
| 5.364 | 5.96 | sa_float=0 |

Asymmetric: 3.236 KB in 4.33 rounds already dominates round3 in both bytes and rounds.

## Reproduce

Files:
- Code: none of its own; the scripts build `../round3/sim.cpp`.
- Runners (`runs/`): `common.sh` (shared settings), `run.sh` (one row), `sweep1.sh`,
  `sweep5.sh` (stress rows `st_*` for `stress.jsonl` and seed-1 `rf_*` rows) and `sweep6.sh` (seed-1 tuning), `repro.sh` (round3 commands), `final.sh` (eval seeds and stress
  gates); the verifier's `verify/verify.sh` and `verify/vrun.sh`.
- Results (`runs/`): `seed1_tuning.jsonl`, `final.jsonl`, `stress.jsonl`; `verify/results.jsonl`
  and `verify/stress.jsonl` (verifier, fresh seeds).
- Tools: `cmp.py` (field-for-field check against round3), `group.py` (seed means per tag),
  `summ.py` (one line per row).
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the SW-only grids, the reproduction rows and the combined file results.jsonl
  (not kept; it was an exact concatenation of the result files). The seed-1 scripts sweep2-4.sh
  are not kept; their rows are in `seed1_tuning.jsonl`. `sweep5.sh` is kept (see below).

Run in WSL, from inside `runs/`. Each script builds `/tmp/cs/tune/sim` from `../round3/sim.cpp`
if it is missing.

```bash
bash repro.sh                        # round3 commands, seeds 7/13/424242 -> repro.jsonl (remade; not kept)
python ../cmp.py repro.jsonl ../../round3/runs/final.jsonl    # field-for-field check (0 diffs on 176 keys); repro.jsonl is not kept, remake it first
bash sweep1.sh; bash sweep6.sh       # seed-1 tuning -> seed1_tuning.jsonl (the scripts write results.jsonl, see below)
bash sweep5.sh                       # seed-5/6 small-scale stress rows (st_*) -> stress.jsonl, and seed-1 rf_* rows
bash final.sh                        # eval seeds + stress gates -> final.jsonl, stress.jsonl
python ../group.py final.jsonl ; python ../summ.py stress.jsonl
python ../../round3/summ.py ../../round3/runs/final.jsonl    # the round3 rows of the final table (group *_final)
```

Commands, with `FM` = round3's stack (in `common.sh`):

    FM="matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2
        sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2
        sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1"
    # asym, fewest bytes (also <= 6 rounds): 3.236 KB, 4.33 rounds
    sim n=100000 dA=200 dB=2000 trials=8 max_rounds=40 $FM k=4 ratio=5.25 sw_alpha=1.06 sw_alpha2=0.85
    # sym, fewest bytes: unchanged round3 (k=4 ratio=6.0 sw_alpha2=1.0), 5.090 KB, 7.79 rounds
    # sym, same bytes within noise and 1.3 fewer rounds: 5.130 KB, 6.46 rounds
    sim n=100000 dA=1000 dB=1000 trials=8 $FM k=4 ratio=6.25 sw_alpha=1.06 sw_alpha2=1.0
    # sym, <= 6 rounds: 5.364 KB, 5.96 rounds
    sim n=100000 dA=1000 dB=1000 trials=8 $FM k=4 ratio=6.25 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05

The combined raw file results.jsonl is not kept. It was the seed-1 tuning rows followed by the
rows of sw.jsonl and repro.jsonl (both not kept) and of `final.jsonl` and `stress.jsonl`.
The default output of `run.sh` is still that file name, so a re-run of the sweep scripts
writes there. Tags are unique by prefix:
- `s1_`, `t24_`, `rf_`: seed-1 tuning (`seed1_tuning.jsonl`);
- `sw_`, `swf_`: SW-only grids (not kept);
- `sym_r3`, `asy_r3`, `sym_fm`: reproduction (not kept; equal to rows of `../round3/runs/final.jsonl`);
- `fin_`: eval seeds (`final.jsonl`);
- `st_`: stress (`stress.jsonl`).

## Caveats

- **Seed-1 tuning did not transfer for sym.** The symmetric ratio optimum is flatter than the
  seed-to-seed noise of the tail (about ±0.05 KB per 8 trials). So "6.25 vs 6.0" cannot be decided
  from 24 seed-1 trials, and the eval seeds reversed the sign. The rounds and stress improvements
  at 6.25 are consistent across all seeds; the byte change is not.
- **The asym gain relies on staying above a phase transition at about 5.125.** At small scale
  5.25 passed 128/128, but 5.0 at full scale costs +0.2 KB and 3 rounds. So a mis-estimated
  dA/dB that lowered the effective ratio would hurt. Under the inherited convention both parties
  know dA and dB exactly.
- **The sample is small.** There are 24 instances per eval row and 128 per stress gate, which
  cannot certify a failure rate below about 1%.
- **The inherited conventions apply unchanged:**
  - known dA/dB;
  - averages cover successful trials only;
  - the costlayer verdict ack (~1 bit) and the h(D_A) placement are not counted;
  - hash false-accepts are emulated.
- **The <= 6 rounds sym point is at the boundary:** 6.00 / 5.88 / 6.00 rounds per seed, and
  5.86 / 6.08 in the stress runs. It holds a mean of <= 6, not a per-instance maximum of 6.
