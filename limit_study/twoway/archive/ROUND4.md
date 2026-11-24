# Two-way SetX, round 4: tune + irregular + honest, stacked

*Layout (2026-11-23): this summary is in `twoway/archive/`, next to the folders it describes (`tune/`, `irregular/`, `honest/`, `round4/`). In each of them code and notes are at the top, scripts and result files in `runs/`, and verifier re-runs in `verify/`; commands are run from inside `runs/`, with the tools of that folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

Setting as before: n = |A ∩ B| = 100000, uniform matrix. Two cases:
- symmetric: dA = dB = 1000, LB 2.02 KB;
- asymmetric: dA = 200, dB = 2000, LB 2.03 KB, max_rounds 40.

KB is `avg_first_all_KB + avg_r1_KB + avg_rest_KB`, averaged over successful trials (the flattering
round3 convention), unless a row says "honest". Honest KB is `h_KB`: averaged over all trials, with
d estimated, retries charged and every message counted (see the honest section).

Reference: round3's stacked point. Rerun from the round4 binary on seeds 7 / 13 / 424242, it is
field-for-field identical to `round3/runs/final.jsonl`:
- symmetric: **5.090 KB = 2.52x LB, 7.79 rounds**;
- asymmetric: **3.312 KB = 1.63x LB, 4.58 rounds**.

## Bottom line

**Two of the three levers gave verified gains: tune (asymmetric) and irregular (asymmetric
robustness, plus a small symmetric decoder re-tune). They stack. The third lever, honest, is a
measurement: once the flattering conventions are removed, every number grows by about 10%.**

Adversarially verified lever results (verifiers' fresh seeds 31337 / 2718 / 555, 8 trials each):

| lever | case | point | verified KB | x LB | rounds | vs round3 (same seeds) | verdict |
|---|---|---|---|---|---|---|---|
| round3 (reference) | sym | k=4 r6.0 | 5.074 | 2.51 | 7.42 | - | - |
| tune | sym | r6.25 | 5.094 | 2.52 | 6.88 | +0.020 KB, -0.54 rounds | confirmed: no byte gain, fewer rounds |
| tune | sym | r6.25 sa_float=0 SW 1.09/1.05 (<= 6 rounds) | 5.305 | 2.63 | 5.75 | +0.231 | confirmed |
| irregular (b) | sym | bt_warm=0 float_prior=0.5, r6.0 | **5.032** | **2.49** | 7.08 | **-0.042 (-0.8%)** | partially confirmed: the gain is the decoder re-tune, not the graph |
| round3 (reference) | asym | r5.5 | 3.309 | 1.63 | 4.33 | - | - |
| tune | asym | r5.25 alpha2 0.85 | **3.231** | **1.59** | 4.12 | **-0.078 (-2.4%)** | confirmed |
| irregular (a) | asym | kdist=4:0.5,5:0.5 r4.5 | 3.197 | 1.57 | 9.17 | -0.112 (-3.4%) | confirmed as the robust point (16/16 at r4.0) |
| irregular | asym | regular k=4 r4.5 | 3.146 | 1.55 | 8.13 | -0.163 | fragile: r4.25 gives 0/16 |
| honest | sym | round3, fully honest | 5.624 | 2.78 | 9.33 msgs | +0.550 (+10.8%) | confirmed (measurement) |
| honest | asym | round3, fully honest | 3.691 | 1.81 | 7.50 msgs | +0.382 (+11.5%) | confirmed (measurement) |

No verified row has a silent error or a detected failure.

**Stacked round4 points (built and run for this synthesis; NOT adversarially verified).** Seeds
7 / 13 / 424242, 8 trials each, all from `round4/sim.cpp`, 0 silent errors and 0 detected failures
in every row:

| case | point | KB per seed | mean KB | x LB | rounds | vs round3 (same seeds) |
|---|---|---|---|---|---|---|
| sym | **stacked: r6.125, bt_warm=0 float_prior=0.5** | 5.021 / 5.040 / 5.039 | **5.033** | **2.49** | **6.54** | **-0.057 KB (-1.1%), -1.25 rounds**; wins on every seed (-0.022 / -0.110 / -0.038) |
| sym | stacked <= 6 rounds: r6.25 BT sa_float=0 SW 1.09/1.05 | 5.349 / 5.372 / 5.325 | 5.349 | 2.65 | 5.88 | +0.259, -1.91 rounds |
| sym | reference: irregular's point (r6.0 BT) | 5.015 / 5.091 / 5.061 | 5.056 | 2.50 | 7.50 | -0.034 |
| asym | **stacked fewest bytes: kdist=4:0.5,5:0.5 r4.5, SW 1.09/0.9** | 3.188 / 3.217 / 3.209 | **3.205** | **1.58** | **6.37** | **-0.107 (-3.2%)**, +1.79 rounds; wins on every seed |
| asym | **stacked fewest rounds: r5.25 alpha2 0.85** (tune's point; bt re-tune inert here) | 3.235 / 3.247 / 3.227 | 3.236 | 1.59 | **4.33** | -0.076 (-2.3%), -0.25 rounds |

Under honest accounting (same seeds, same binary; also not adversarially verified):

| case | point | flattering KB | honest KB | honest x LB | messages | honest round3 on the same seeds (honest/) |
|---|---|---|---|---|---|---|
| sym | stacked r6.125 BT | 5.033 | **5.600** (5.532 / 5.786 / 5.480) | **2.77** | 10.25 | 5.616 KB, 10.67 msgs |
| asym | stacked mix r4.5 (honest margin 1.0, abort 3.75) | 3.205 | **3.601** (3.502 / 3.676 / 3.625) | **1.77** | 10.75 | 3.795 KB, 8.17 msgs (**-0.194, -5.1%**) |
| asym | stacked r5.25 (honest margin 1.075) | 3.236 | 3.808 (3.705 / 3.911 / 3.807) | 1.88 | 8.21 | 3.795 (no gain) |

Two findings came only from stacking:
- **In the honest setting the asymmetric winner changes.** tune's asym gain (ratio 5.25, sitting
  just above a cost transition) disappears: the PSE estimate of d has about 12% rms error, much
  more than the 0.25 ratio step, so the sizing margin has to bring the effective ratio back to
  about 5.65. The 4/5 degree mix is flat down to ratio 3.75, so it can run with margin 1.0 and a
  low abort threshold. It saves 0.19 KB honestly, against 0.03 KB flattering-over-tune.
- **The bt re-tune breaks the asymmetric mix below 4.5.** With bt_warm=0 the mix at ratio 4.25
  goes 6/24 (18 detected failures) on seed 1. With bt_warm=1 it goes 24/24 (3.180 KB). This is
  combined_bt's known need for warm starts in asym at low ratio. So the symmetric command uses
  bt_warm=0 and the asymmetric commands keep bt_warm=1.

## Stacked commands

Build, from inside `round4/runs/`: `g++ -O3 -march=native -std=c++17 -o sim ../sim.cpp -lpthread`. Let `FM` be

    matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03
    decoder=bt bt_mode=2 sa_float=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4
    sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1

Then:

    # symmetric, fewest bytes (5.033 KB, 6.54 rounds)
    ./sim n=100000 dA=1000 dB=1000 trials=8 $FM ratio=6.125 sw_alpha2=1.0 bt_warm=0 float_prior=0.5
    # symmetric, <= 6 rounds (5.349 KB, 5.88 rounds)
    ./sim n=100000 dA=1000 dB=1000 trials=8 $FM ratio=6.25 bt_warm=0 float_prior=0.5 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05
    # asymmetric, fewest bytes (3.205 KB, 6.37 rounds)
    ./sim n=100000 dA=200 dB=2000 max_rounds=40 trials=8 $FM kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha=1.09 sw_alpha2=0.9
    # asymmetric, fewest rounds (3.236 KB, 4.33 rounds)
    ./sim n=100000 dA=200 dB=2000 max_rounds=40 trials=8 $FM bt_warm=1 ratio=5.25 sw_alpha2=0.85

Honest versions: append `honest=1 est=1 est_m=128 sw_dscale=1.1` and then
- sym: `est_margin=1.15 abort_ratio=5.5`;
- asym mix: `est_margin=1.0 abort_ratio=3.75`;
- asym r5.25: `est_margin=1.075 abort_ratio=4.5`.

Use `honest=1 est=0` for honest accounting with oracle d.

## Merge and reproduction

`round4/sim.cpp` is a 3-way merge (`git merge-file`, base round3/sim.cpp) of `irregular/sim.cpp`
and `honest/sim.cpp`. tune's source was byte-identical to round3's (its copy is not kept; the tune
scripts build `round3/sim.cpp`), so it contributes knob values only. There were 11 conflict hunks, resolved by hand:
- Params, the parser and the output section: keep both. Honest's JSON tag is renamed to
  `"variant5":"honest"`, because both levers printed `"variant4"`.
- `element_rows` takes irregular's per-element degree and honest's matrix `salt`.
  `build_instance` / `build_cols` use honest's split (sets kept, matrix rebuilt on a retry) with
  irregular's CSR edge storage.
- `sw_first_message`: irregular's per-row-class Alice model, plus honest's Bob-side model (plane-0
  re-estimate of d) as a per-class vector.
- **Honest code is generalised to kdist.** Every honest model that used k now uses the public mean
  degree kavg (Alice's SW rate load, Bob's plane-0 and y mod 8 MLEs of d, and his Skellam priors).
  `mle_d_mod` takes k as a double. With regular k, kavg == (double)k, so nothing changes bit for bit.
- **Refused:** `honest=1` with `rowsplit`. rowsplit's per-block SW priors use the true dA and dB,
  and rowsplit is a negative lever anyway.

Reproduction, all 0 differences (avg_secs excluded). The seed-1 rows were written by
`round4/runs/repro.sh` and checked by `round4/runs/check_repro.sh`; that raw file
(`repro.jsonl`) is not kept, and running the two scripts again remakes and checks it. The full-scale comparisons
read the kept `round4/runs/final.jsonl` and are made by `round4/runs/check_final.sh`.
- seed 1, small scale, trace on:
  - round3 sym, round3 asym and round3 + bt re-tune vs round3's binary: 177 shared fields each;
  - kdist (asym mix), rowsplit and kdist + bt vs irregular's binary: 184 each;
  - honest sym, honest asym and honest oracle vs honest's binary: 221 each;
- full scale, seeds 7 / 13 / 424242 against the lever result files:
  - round3 sym and asym vs `round3/runs/final.jsonl`: 176 fields;
  - irregular's bt point vs `irregular/runs/final.jsonl`: 183;
  - tune's asym point vs `tune/runs/final.jsonl`: 176.

## Picking the stacked point (seed 1 only; `round4/runs/tune1.jsonl`)

Selection rules, fixed before the runs:
- sym: lowest seed-1 KB, with ties (within 0.02 KB) going to fewer rounds;
- asym: fewest bytes at a ratio at least 0.25 above any observed failure, plus a separate
  fewest-rounds point;
- every pick must pass the stress gate.

Symmetric, 24 trials, BT = `bt_warm=0 float_prior=0.5`. The round3-knob numbers are tune's seed-1
rows (`tune/runs/seed1_tuning.jsonl`):

| ratio | round3 knobs KB / rounds | + BT KB / rounds | first / r1 / r2 / later+ver (ver) | suspects |
|---|---|---|---|---|
| 5.875 | - | 5.069 / 7.08 | 2.691 / 1.517 / 0.400 / 0.461 (0.146) | 22.9 |
| 6.0 | 5.124 / 7.29 | 5.084 / 7.29 | 2.728 / 1.531 / 0.398 / 0.427 (0.137) | 21.5 |
| **6.125** | 5.103 / 6.71 | **5.070 / 6.46** | 2.758 / 1.546 / 0.385 / 0.381 (0.118) | 18.6 |
| 6.25 | 5.087 / 6.83 | 5.072 / 6.54 | 2.802 / 1.564 / 0.368 / 0.338 (0.116) | 18.2 |
| 6.25 + sa_float=0 SW 1.09/1.05 | 5.289 / 5.62 (8 trials) | 5.280 / 5.75 | 2.830 / 1.564 / 0.368 / 0.518 (0.374) | 57.6 |

- BT and the ratio interact. BT saves 0.040 KB at 6.0, 0.033 at 6.125 and 0.015 at 6.25, because it
  only acts on the tail, and the tail shrinks with ratio.
- The four BT ratios are within 0.015 KB of each other. 6.125 is chosen for its fewer rounds; 5.875
  was also ruled out because the verifier saw the 5.75 stress gate fail.

Asymmetric, 24 trials:

| point | ok | KB | rounds | note |
|---|---|---|---|---|
| r5.25 a2 0.85 (bt_warm=1) | 24/24 | 3.226 | 4.08 | tune's point |
| r5.25 a2 0.85 + BT | 24/24 | 3.226 | 4.08 | bit-identical: BT is inert in asym above the transition |
| r5.125 + BT | 24/24 | 3.239 | 5.67 | just below seed 1's transition |
| regular r4.5 + BT | 24/24 | 3.145 | 7.42 | the known cliff (r4.25 0/8), not eligible |
| mix r4.5, bt_warm=1, SW 1.06/0.8 | 24/24 | 3.201 | 9.12 | irregular's point; 5.25 SW msgs |
| mix r4.5 + BT | 24/24 | 3.206 | 8.79 | |
| **mix r4.25 + BT** | **6/24** (18 detected) | 3.157 | 11.67 | **BT breaks the mix's margin** |
| mix r4.25, bt_warm=1 | 24/24 | 3.180 | 11.54 | margin restored |
| mix r4.5, bt_warm=1 float_prior 0.5 | 24/24 | 3.201 | 9.12 | float_prior inert; bt_warm is the cause |
| **mix r4.5, bt_warm=1, SW 1.09/0.9** | 24/24 | **3.200** | **6.29** | **chosen**: SW msgs 5.25 -> 2.42 for free |
| mix r4.0 + BT | killed | - | - | runs went to max_rounds (slow, failing) |

- **The SW margin fix for the mix is new.** The mix raises the load per counter (kavg 4.5), and the
  SW code was tuned at k=4 load, so plane 1/2 NACK about 2.6 times per run. Raising the margins to
  1.09 / 0.9 costs nothing in bytes and saves 2.8 rounds on seed 1 (3.0 on the eval seeds, against
  irregular's 9.17).

Honest settings (seed 1, 16 trials):

| point | honest KB | msgs | aborts |
|---|---|---|---|
| sym r6.0 BT, margin 1.15 (honest's default) | 5.603 | 9.50 | 0 |
| sym r6.0 BT, margin 1.10 | 5.674 | 10.00 | 1 |
| asym r5.25, margin 1.025 | 3.876 | 8.94 | 1 |
| asym r5.25, margin 1.075 | **3.792** | 8.12 | 0 |
| asym mix r4.5 (SW 1.06/0.8), margin 1.0, abort 3.75 | **3.730** | 12.94 | 1 |
| asym mix r4.5, margin 1.025, abort 4.5 (honest's default) | 4.807 | 12.75 | 7 |

- The mix needs a low abort threshold. honest's default of 4.5 aborts every underestimate, which
  wastes 1.1 KB.
- The honest seed-1 sym cell was run at ratio 6.0. The eval run uses the chosen 6.125, with the same
  estimator settings.

## Stress gates (n=20000, seeds 5 and 6, 64 trials each; `round4/runs/stress.jsonl`)

| point | ok | detected | silent | KB (small) | rounds |
|---|---|---|---|---|---|
| sym round3 r6.0 (this binary) | 126/128 | 2 | 0 | 1.098 | 7.98 (reproduces round3's 126/128) |
| **sym stacked r6.125 BT** | **128/128** | 0 | 0 | 1.094 | 7.75 |
| sym stacked <= 6 rounds | 128/128 | 0 | 0 | 1.116 | 5.88 |
| asym round3 r5.5 | 128/128 | 0 | 0 | 0.708 | 5.20 |
| asym stacked r5.25 | 128/128 | 0 | 0 | 0.701 | 5.53 |
| **asym stacked mix r4.5** (dA=40 dB=400) | **128/128** | 0 | 0 | 0.688 | 6.85 |
| honest sym stacked | 128/128 final (126 first attempt, 2 aborts retried) | 0 | 0 | 1.345 (honest) | 10.03 msgs |
| honest asym mix | 128/128 final (122 first attempt; 5 aborts + 1 detected, all retried) | 0 | 0 | 1.004 (honest) | 11.48 msgs |
| honest asym r5.25 | 128/128 final (127 first attempt) | 0 | 0 | 0.953 (honest) | 8.66 msgs |

Every chosen point is at least as reliable as round3's 126/128, with 0 silent errors.

- **At small scale the honest mix loses to the honest regular point** (1.004 against 0.953 KB). With
  dA = 40, the PSE error per instance is larger relative to d, and 6/128 first attempts fail.
- The honest stress for the three honest rows is in `round4/runs/stress.jsonl` (tags `hst_*`).

## Per-message breakdown (eval seeds, means over 24 trials, KB)

| part | round3 sym | stacked sym | stacked sym honest | round3 asym | stacked asym mix | stacked asym mix honest |
|---|---|---|---|---|---|---|
| pre-message (PSE + \|B\| + h(B)) | - | - | 0.215 | - | - | 0.215 |
| first message (incl. NACKs) | 2.735 | 2.762 | 3.120 | 2.703 | 2.567 | 2.693 |
| r1 | 1.533 | 1.549 | 1.648 | 0.551 | 0.564 | 0.568 |
| r2 | 0.377 | 0.370 | 0.315 | 0.028 | 0.044 | 0.056 |
| later residuals + zero msg + set hash | 0.310 | 0.233 | 0.167 | 0.024 | 0.020 | 0.029 |
| S_A verification | 0.135 | 0.119 | 0.135 | 0.007 | 0.009 | 0.039 |
| **total** | **5.090** | **5.033** | **5.600** | **3.312** | **3.205** | **3.601** |
| rounds / messages | 7.79 | 6.54 | 10.25 msgs | 4.58 | 6.37 | 10.75 msgs |
| suspects | 21.2 | 18.7 | 21.2 | 1.0 | 1.4 | 6.2 |

- The honest "first" includes the 56-bit header, and the honest r1 includes the 20-bit dhat2.
- In the honest columns, rest is split into later and verification with the flattering-view
  b_verify_KB of the first attempt.
- Stacked sym first message: l = 12250, H(y mod 8) = 2.60 KB. Planes: 1.535 raw, 1.055 and 0.172
  coded.
- Stacked asym mix: l = 9900, H = 2.43 KB.

## Per lever

### tune (`twoway/archive/tune/`): operating-point re-tune, no code

- **Mechanism.**
  - The SW first message is separable: it has its own RNG stream, and Bob ends it holding exactly
    y mod 8. So its margins could be tuned per plane with `sw_only=1`.
  - In the asymmetric case, Bob's first decode has a sharp phase transition near ratio 5.125. Above
    it he decodes almost all 2000 uniques at once.
- **What worked.**
  - Asym ratio 5.25 with alpha2 0.85: -2.4% verified, and fewer rounds, on every seed.
  - Sym ratio 6.25 cuts rounds and is cleaner in stress (128/128).
  - sa_float=0 with SW margins that never NACK is the cheapest route to <= 6 rounds.
- **What failed.**
  - No symmetric byte gain: the cost minimum is flat between 6.0 and 6.25 to about ±0.04 KB, below
    seed noise, and seed 1's pick reversed on the eval seeds.
  - bt_margin is inert in [2, 8]. k=5 and k=3 lose. later_pq=2 costs more at k=4.
- **Verifier concerns.** The rounds saving at 6.25 is -0.54 on fresh seeds, not -1.33. The asym
  transition is seed-dependent: on fresh seeds 5.125 was even cheaper, and the cliff lies between
  5.0 and 5.125. It is a cost cliff, not a success cliff. The asym SW pair was never run jointly on
  seed 1.
- **In the stack.** The asym r5.25 point carries over bit for bit. In the honest setting it is
  worth nothing (see the bottom line), because the estimator error is larger than its ratio step.

### irregular (`twoway/archive/irregular/`): load per counter via the graph, plus the bt re-tune

- **Mechanism.**
  - (a) kdist: per-element degree is a public function of the key.
  - (a') rowsplit: a two-block row-irregular graph.
  - (b) bt_warm=0 float_prior=0.5: the local search may drop stale commits, and floating mirrors
    explain more of the other side's ghosts.
  - (c) A plane-0 syndrome, ruled out by arithmetic (at most 0.033 KB).
- **What worked.**
  - (b): -0.042 KB sym verified. All of it is in later messages and verification; r1 is
    bit-identical.
  - (a) in asym: the 4/5 mix decodes 1987/2000 in Bob's first decode at 4.5 (against 1946 for
    regular). The cliff moves from 4.25 to below 3.75.
- **What failed.**
  - No symmetric degree mix beats regular k=4. Each edge raises every row's load. Degree-3
    elements are hallucination magnets (commons outnumber uniques 100:1). The symmetric first
    decode is noise-limited, so no decoding wave forms, which is the same reason spatial coupling
    fails.
  - rowsplit gives only -0.03 to -0.05 KB of first message (most of the concavity gain is in raw
    plane 0), while suspects explode.
- **Verifier concerns.** The symmetric gain comes from the decoder knobs, not the graph. Regular
  r4.5 is fragile (0/16 at 4.25). The mix point doubles the rounds.
- **In the stack.** Two interactions:
  - BT and kdist conflict below asym 4.5 (bt_warm=0 kills the mix's margin);
  - the mix's NACK rounds are mostly a mis-sized SW margin, fixable for free.

  Net: the mix becomes the best asym point flattering (3.205 KB) and, by a wider gap, honest
  (3.601 KB).

### honest (`twoway/archive/honest/`): what the protocol really costs

- **Mechanism.**
  - A counted pre-message (|B|, h(B), parity-strata estimator) gives Alice dhat1. She sizes l with
    a margin.
  - Bob re-estimates d for free, from plane 0 and then from y mod 8, and announces dhat2 (20 bits).
  - Early abort and charged retries; averages over all trials.
  - The verdict ack, the h(D) placement and Alice's first message are counted.
- **What worked.**
  - Oracle-d honest accounting costs only +0.008 KB and +2 messages.
  - The retry path is sound: at margin 0.85, 95/128 first attempts abort and all 128 still
    succeed.
  - The overhead shrinks at n=1M (+6.4% sym, +6.6% asym).
- **What failed.**
  - The PSE is expensive at n=100k: 0.215 KB for 12% rms error, so l needs a 15% margin (about
    +0.35 KB of first message, +0.1 KB of r1).
  - The SW margin is tuned to one load, so shifts in effective ratio cost NACKs.
- **Verifier concerns (nits; no number changes):**
  - the SW syndrome lengths are implicit (<= 0.005 KB if sent);
  - the PSE level count uses max(|A|, |B|);
  - the MLE search range uses the simulator's union size;
  - no ack is charged after a nonzero-residual failure.
- **In the stack.**
  - The honest driver merged cleanly and generalises to kdist through kavg.
  - The stacked sym point gains only 0.016 KB honestly: the honest effective ratio is about 7, where
    the tail BT acts on is already small.
  - The mix is the one lever that pays off more under honest accounting: its flat cost curve
    absorbs the estimator error, which is exactly what honest sizing needs.

## Honest-accounting picture

| scale | case | flattering KB (x LB) | honest, oracle d | fully honest KB (x LB) | source |
|---|---|---|---|---|---|
| n=100k | sym, round3 | 5.090 (2.52) | 5.098 | 5.616 (2.78) | honest/, seeds 7/13/424242 |
| n=100k | sym, round4 stacked | 5.033 (2.49) | 5.041 | **5.600 (2.77)** | round4, same seeds, not verified |
| n=100k | asym, round3 | 3.312 (1.63) | 3.320 | 3.795 (1.87) | honest/ |
| n=100k | asym, round4 r5.25 | 3.236 (1.59) | 3.245 | 3.808 (1.88) | round4 |
| n=100k | asym, round4 mix r4.5 | 3.205 (1.58) | - | **3.601 (1.77)** | round4 |
| n=1M | sym, round3 | 49.51 (2.45) | 49.51 | 52.66 (2.60) | honest/, 2 seeds x 4 trials |
| n=1M | asym, round3 | 32.44 (1.59) | 32.45 | 34.59 (1.70) | honest/ |

- **n=1M was not run for the stacked points** (about 3.5 min per instance). Extrapolation only, as
  an estimate:
  - sym: the -1.1% flattering gain is all in the tail, which is a similar share at 1M (rest + r2 =
    7.2 of 49.5 KB). That suggests about 49.0 KB flattering. Honest would stay near 52.5 KB, since
    the honest effective ratio is well above 6.
  - asym mix: at 1M the PSE (m=512) has 1.5-8% error, so the mix's honest advantage should shrink,
    roughly to its flattering -3%, or about 33.5 KB honest. Unmeasured.
- The verified honest overhead (+10.8% sym, +11.5% asym at n=100k) is almost all the unknown d.

## Remaining gap (stacked sym, flattering 5.033 KB / honest 5.600 KB, LB 2.02)

| part | KB | share | comment |
|---|---|---|---|
| first message | 2.762 | 55% | H(y mod 8) = 2.60 at l=12250; plane 0 raw 1.535 (H0 ~0.95 bit/counter); about 0.16 above entropy |
| r1 | 1.549 | 31% | within about 0.1-0.2 KB of its genie bound (round3); no codec reached it |
| r2 | 0.370 | 7% | per-row coding floor |
| later + zero msg + hash | 0.233 | 5% | |
| verification | 0.119 | 2% | about 19 suspects |
| honest extra: PSE | 0.215 | | fixed cost, independent of d |
| honest extra: sizing margin (first + r1) | about 0.46 | | 15% margin for a 12% rms estimate |

The structural gap is unchanged: the first message alone is 1.37x LB, and its entropy only falls
with the load per counter. Every graph change that lowered the load at the same decodability
(degree mixes, row splits, coupling) has failed in the symmetric case, because Bob's first decode
is noise-limited by Alice's undecoded uniques. Honestly, the largest single removable item is now
the d estimate (+0.5-0.6 KB).

## Next 3 steps

1. **Adversarially verify the stacked points**, then cut the honest d overhead.
   - Verify: fresh seeds plus stress for the sym BT r6.125 point, the asym mix SW 1.09/0.9 point
     and their honest versions.
   - Then cut the overhead:
     - an abort right after plane 0 (Bob's dhat_p0 is already 2% accurate), which wastes half a
       first message on an underestimate;
     - a load-dependent SW alpha;
     - possibly folding the PSE into the first message (Alice sends plane 0 at a deliberately
       oversized l, and Bob tells her dhat_p0 to trim planes 1/2).

   The honest margin cost (about 0.46 KB) is the largest movable term.
2. **Make the symmetric case tolerant of under-sizing, as the mix did for asym.** The honest sym
   curve has a cliff below 5.75. A decoder or graph that is flat down to 5.0 would let the honest
   margin drop from 1.15 to about 1.0 and save about 0.3 KB.
   - Candidates: a k=4/5 mix with a 4/5-aware bt warm start, or degree-5 only for elements whose
     key hash says so, at small weight.
   - Measure honestly. Flattering numbers cannot show this gain.
3. **Paper scale for the stacked points** (n=1M, at least 2 seeds x 4 trials, honest and
   flattering). Also a 1000-instance small-scale batch per point, to bound failure rates near 1e-3.
   The asym mix at small scale had 6/128 first-attempt failures under honest sizing.

## Files (`twoway/archive/round4/`)

- Code: `round4/sim.cpp`, the merged source.
- Runners:
  - `round4/runs/build.sh` builds the merged source, plus the round3, irregular and honest
    reference binaries, into `/tmp/cs/round4/`; `round4/runs/env.sh` holds the shared commands
    and the runner.
  - `round4/runs/tune1.sh`, `round4/runs/tune2.sh`: seed-1 tuning, written to
    `round4/runs/tune1.jsonl` (including the honest cells).
    Seed-1 tuning was run as `bash tune1.sh sym; bash tune1.sh asym; bash tune1.sh honest` and
    then `bash tune2.sh a; bash tune2.sh h`, all writing to tune1.jsonl (formerly chained by
    chain1.sh and chain2.sh, which are not kept). These commands are run from inside
    `round4/runs/`.
  - `round4/runs/chain3.sh` runs the stress gates (`round4/runs/stress.sh`) and the finals
    (`round4/runs/final.sh`); `round4/runs/hstress.sh` runs the honest stress gates. The
    `st_asy_mix` and `h_st_asy_mix` rows were run with other values than the script's defaults;
    a comment at the top of `round4/runs/chain3.sh` gives them.
  - `round4/runs/repro.sh` and `round4/runs/check_repro.sh` remake and check the seed-1
    reproduction rows; `round4/runs/check_final.sh` does the full-scale comparisons.
- Results: `round4/runs/tune1.jsonl`, `round4/runs/stress.jsonl`, `round4/runs/final.jsonl`, and
  `round4/runs/verify_independent.jsonl` (an independent re-check by
  `round4/runs/verify_independent.sh`, summarised in `TWOWAY_REPORT.md`).
- Tools: `round4/summ.py` (one line per row), `round4/agg.py` (per-tag seed means),
  `round4/cmp.py` (field-for-field compare). For example, from inside `round4/runs/`:
  `python ../agg.py final.jsonl`.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the raw reproduction rows (not kept; `repro.sh` remakes them).

## Files behind the numbers

Paths are relative to `twoway/archive/`.

- **Bottom-line lever table** (verified, seeds 31337 / 2718 / 555): round3 reference in
  `round3/runs/final.jsonl`; tune in `tune/verify/results.jsonl` and `tune/verify/stress.jsonl`
  (`tune/verify/verify.sh`, `tune/verify/vrun.sh`); irregular in `irregular/verify/results.jsonl`
  (`irregular/verify/verify.sh`, `irregular/verify/run.sh`); honest in `honest/verify/results.jsonl`
  (`honest/verify/run.sh`, `honest/verify/run2.sh`, `honest/verify/run3.sh`, means by
  `honest/verify/agg.py`).
- **Stacked round4 table** and **honest-accounting stacked table**: `round4/runs/final.jsonl`,
  written by `round4/runs/chain3.sh` through `round4/runs/final.sh` (see the comment in
  `round4/runs/chain3.sh` for the mix rows); seed means by `round4/agg.py`. The "honest round3 on
  the same seeds" column is from `honest/runs/results.jsonl` (`honest/runs/final.sh`).
- **Reproduction**: the seed-1 part by `round4/runs/repro.sh` and `round4/runs/check_repro.sh`
  (raw rows not kept); the full-scale part by `round4/runs/check_final.sh` on
  `round4/runs/final.jsonl`.
- **Picking tables** (sym, asym, honest settings): `round4/runs/tune1.jsonl`, written by
  `round4/runs/tune1.sh` and `round4/runs/tune2.sh`. The round3-knob column is from
  `tune/runs/seed1_tuning.jsonl` (`tune/runs/sweep1.sh`, `tune/runs/sweep6.sh`).
- **Stress gates**: `round4/runs/stress.jsonl`, written by `round4/runs/stress.sh` (called from
  `round4/runs/chain3.sh`) and `round4/runs/hstress.sh` (tags `hst_*`).
- **Per-message breakdown** and **remaining-gap table**: `round4/runs/final.jsonl` (tags `r3_sym`,
  `st_sym`, `h_st_sym`, `r3_asy`, `st_asy_mix`, `h_st_asy_mix`).
- **Honest-accounting picture**: the round3 rows at n=100k and n=1M from
  `honest/runs/results.jsonl` (`honest/runs/final.sh`, `honest/runs/paper.sh`; tables by
  `honest/agg.py`); the round4 rows from `round4/runs/final.jsonl` (oracle-d column: tags
  `o_st_*`). The honest n=1M figures 52.66 and 34.59 KB are the seed means of the field `h_KB`
  in the `paper_h_sym` and `paper_h_asy` rows of `honest/runs/results.jsonl`.
- **Per-lever sections**: the lever notes `tune/NOTES.md`, `irregular/NOTES.md` and
  `honest/NOTES.md` name the files behind their numbers.
