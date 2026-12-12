# combined_bt: backtrack's bt decoder on the combined stack

*Layout (2026-11-23): code and notes are in this folder, scripts, result files and logs in `runs/`, and the independent re-runs on fresh seeds in `verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

`sim.cpp` is a copy of `../combined/sim.cpp` with backtrack's `decoder=bt` (BP, then a
margin-verified local flip/swap search on the exact posterior of the party's view) ported onto it.
The combined stack is kept: first=sw (mod-8 protocol), ctx=1, fp=sa containment check with the
overflow list, sethash, commit_llr=1, and the SW list/nodup decoder fixes. Nothing outside this
directory was modified.

## Bottom line

On seeds 7, 13 and 424242 (8 trials each, so 24 instances per row), every row decoded both sets
on 24/24 instances with 0 silent errors.

| case | scheme | ratio | KB | x LB | rounds | first | r1 | rest |
|---|---|---|---|---|---|---|---|---|
| sym | combined (combined binary) | 7.5 | 6.200 | 3.07 | 4.63 | 3.537 | 2.119 | 0.545 |
| sym | **combined_bt, fewest bytes** | **5.0** | **5.583** | **2.76** | 7.50 | 2.800 | 1.739 | 1.044 |
| sym | combined_bt, SW plane-1 margin 1.12 (fewer rounds) | 5.0 | 5.597 | 2.77 | 6.25 | 2.820 | 1.739 | 1.038 |
| sym | combined_bt, safer ratio | 5.5 | 5.733 | 2.84 | 6.25 | 2.943 | 1.819 | 0.971 |
| sym | combined_bt without sa_float | 5.0 | 5.737 | 2.84 | 7.17 | 2.800 | 1.739 | 1.198 |
| asym | combined (combined binary) | 5.0 | 3.607 | 1.78 | 3.46 | 2.943 | 0.632 | 0.032 |
| asym | **combined_bt** | **4.5** | **3.597** | **1.77** | 5.46 | 2.790 | 0.688 | 0.119 |
| asym | combined_bt, SW 1.12 | 4.5 | 3.620 | 1.78 | 4.63 | 2.813 | 0.688 | 0.119 |

LB = 2.02 KB (sym) and 2.03 KB (asym). Columns:
- KB is `avg_total_best_KB`.
- first is the SW first message, including its NACK increments.
- r1 is Bob's first residual message, including its verification bits.
- rest is everything else.

The fewest-bytes rows use `sym_btp` / `asym_btp`. Per-seed sym KB: 5.61 / 5.51 / 5.63, against
6.20 / 6.20 / 6.20 for combined.

- **Symmetric: -0.62 KB (-10%), from 3.07x to 2.76x LB.** This is the first time the decoder, not
  the coding, has moved the combined stack. It costs about +2.9 rounds (4.6 to 7.5). With SW
  plane-1 margin 1.12, the cost is +1.6 rounds (6.25) for +0.014 KB.
- **Asymmetric: no real gain.** -0.01 KB is within seed noise (seed 424242: 3.62 vs 3.60), and it
  costs +2 rounds. bt lets asym decode down to ratio 3.0 (8/8), but below 4.5 the total grows.

### Net effect of the lower ratio (the hypothesis)

Symmetric, combined at 7.5 vs combined_bt at 5.0, means over the 3 seeds:

| term | combined 7.5 | bt 5.0 | change |
|---|---|---|---|
| first message (SW) | 3.537 | 2.800 | **-0.737** |
| r1 (Bob's first residual) | 2.119 | 1.739 | **-0.380** |
| r2 (Alice's first residual + answers) | 0.383 | 0.475 | +0.09 |
| S_A verification (all hashes, counts, answers, overflow) | 0.142 | 0.326 | +0.18 |
| r3+ residuals, final message, set hashes | 0.04 | 0.24 | +0.20 |
| **total** | **6.200** | **5.583** | **-0.617** |

What the table shows:
- **The first message does not scale with l.** l falls by a third (15000 to 10000 counters), but
  the first message falls only 21%. The cost per counter rises with load, from 1.89 to 2.24 bits.
  The task's guess of about 2.6 KB at ratio 5.5 is too low: it measured 2.94 KB.
- **r1 shrinks rather than grows.** bt decodes far more of Bob's elements in round 1. Bob's first
  decode at 5.0 gets 831 true and 47 false commits, against 243 true and 33 false for BP's
  LLR > 1 rule (`diag_5.0.log`). r1 also has fewer counters to code.
- **The price is hallucinations.** Bob's round-1 false commits are mirrored by Alice into common
  pairs. The S_A check catches every one, at about 57 + 1 bits each. Suspects per run rise from 19
  to 46 (86 without sa_float), and repairing them adds 1-3 rounds.

## Design

### 1. bt's posterior uses the party's actual mod-8 view

Under first=sw, Bob never learns y exactly, only y mod 8: plane 0 raw plus planes 1-2 as SW
syndromes. All residual messages are also coded mod 8, so **neither party ever holds exact
counters, in any round.** This corrects a premise of the task: combined does not switch to exact
residuals after the first decode. combined's BP already works on the centred residues
w_j in (-4, 4] in every decode, with cyclic check nodes (sum of own edges - Poisson noise = w_j
mod 8).

bt uses exactly that view and the matching likelihood. For row j with c_j candidates set to 1:

    g_j(c) = log sum_{t>=0} Poi( ((c - w_j) mod 8) + 8t ; mu_j )
    log P(x | view) = sum_j g_j(c_j(x)) + sum_v x_v prior_v

- **mu_j** is jointdec's exact noise mass, `decoder=bt` = jd BP + search. It is computed from the
  party's own centred residues as T = k d_own - sum w, spread over the public row profile.
- **Agreement with backtrack.** g_j is backtrack's exact rule whenever the true noise count is
  below 8. The mod-8 form is also the likelihood the BP check node uses, so BP and the search
  optimise the same model.
- **Penalty and repair.** Backtrack's "c < w impossible" penalty becomes the aliased tail. With
  noise mu ~ 0.3, residue 7 costs about -16 nats, and about -73 nats late in the protocol.
  `dfs_repair` treats rows with a negative centred c - w as deficits.
- **Precomputation.** A table of 8 values per row is built once per decode.

Honesty: the search reads only the view (r and y mod 8, own commits), public counts and its own
BP output. Ground truth appears only in `verbose>3` prints.

### 2. What floats under fp=sa

In backtrack, `bp_float` floated candidates blocked by SMF / diff avoidance, so that they could
explain the other party's ghost +1s instead of the search inventing elements around a clamped
ghost.

**fp=sa has no avoidance blocking at all.** The only blocked candidates are final knowledge:
- **Reverted confirmed pairs** (`blocked_forever`): Alice answered "in A". These are known common,
  and both sides reverted them in the same message, so no ghost is left for them to explain.
  Floating them would only let the search re-use a known-common element. They stay clamped to 0.
- **Certified elements** (`certified`): Alice answered "not in A", so they are known to be in B\A.
  They stay clamped to 1.

So backtrack's `bp_float=1` is a no-op here (it is implemented, and it excludes these two sets).
Unblocked ghosts are free to be mirrored, and the S_A check reverts the pair cheaply, so the
natural port floats nothing (`sym_bt_nofloat`: 5.74 KB, already -0.46 KB vs combined).

**What does float (`sa_float=1`): Bob's suspected mirrors of Alice's commits.** These are
candidates whose k rows have *become* all-covered by S_A since Bob's previous decode, and which
are not committed, reverted or certified.
- **It is honest.** Bob holds S_A = M x_A exactly: the residues (r - y + M x_B) mod 8 plus Alice's
  overflow list.
- **What happens while floating.** They take part in BP and the search with prior `float_prior`,
  so they can explain the +1s on their rows. They are not newly committed in that decode, and are
  free one Bob turn later.
- **Why it pays.** In Bob's second decode, the new coverage comes mostly from Alice mirroring
  Bob's round-1 hallucinations (`diag_5.0_saf.log`: 1183 floating, 33 of them true B\A elements).
  Those mirrors are reverted by the very check they trigger. One turn later the coverage is gone,
  so the true elements commit uncovered and never become 57-bit suspects.
- **Measured.** Suspects 86 to 46, verification 0.63 to 0.33 KB, net -0.15 KB on all three seeds,
  for about +0.3 rounds. `float_prior` (0.1 / 0.3 / 0.5) changes nothing.
- **Alice floats nothing.** She cannot compute Bob's counts S_B, because she never learns y or
  M1_B.

**Progress rule.** A decode that deferred floating candidates it would have committed
(`deferred > 0`) counts as progress for the inherited FINISHED rule. Without this, FINISHED fired
while one true element was floating: 2 of 4 small-scale stress failures, the same failure mode
that backtrack's verifier found at asym 3.0. With no floating, deferred is always 0 and this is
combined's rule.

### 3. Warm start (`bt_warm=1`)

Backtrack starts the search from BP's hard decisions. At asym 4.0 Bob's BP collapses: the LLR > 1
rule gets 7 of 2000. The search rescues the first decode (1943 true, 23 false), but in every later
decode it restarts from the same bad BP fixed point. It rediscovers and re-hallucinates, giving
0/8, 1430 suspects and ~760 s per trial (`diag_asym_4.0.log`).

`bt_warm=1` starts from (current commits) OR (BP > 0). This decodes asym 4.0 in 3 decodes
(`diag_asym_4.0_warm.log`), and every asym ratio down to 3.0 then succeeds 8/8. It changes
nothing at sym 5.0 (5.58 vs 5.58 KB).

### 4. bt-off reproduces combined field for field

`repro_check.sh` builds both binaries. It runs 5 configurations on each and compares every one of
combined's 90-91 JSON keys, except `avg_secs`; the `per_msg` traces are included. The result is
**ALL IDENTICAL** (`repro_check.log`, final binary). The configurations:
1. the combined best stack, small scale, 12 trials;
2. sym full scale, seed 7;
3. asym full scale, seed 13;
4. the baseline BP default flags;
5. costlayer's fp=end stack.

combined_bt only appends keys: `variant2`, `bt*`, `sa_float`, `avg_r1_KB`, `avg_r2_KB`,
`avg_rest_KB`, `detected_failures` and so on. The BP decode was refactored into
`bp_core()` + `apply_commit()` with the same arithmetic.

New keys:
- `decoder=bt` (jd BP + search);
- `bt_mode` (2 = margin only, used throughout);
- `bt_margin`, `bt_margin_first`, `bt_floor`, `bt_warm`, `bt_dfs`, `bt_dfs_nodes`, `bt_ls`;
- `bp_float`, `float_prior`, `sa_float`.

## Ratio sweep (tuning seed 1, 8 trials; `sweep.jsonl`; scripts `sweep.sh`, `sweep_warm.sh`, `sweep2.sh`, `sweep3.sh`, `sweep_asym_sw.sh`)

Symmetric. bt rows have sa_float=0 / bt_warm=0 unless marked.

| decoder | ratio | ok | rounds | KB | first | r1 | rest | verify | suspects |
|---|---|---|---|---|---|---|---|---|---|
| jd (combined) | 7.5 | 8/8 | 5.25 | 6.220 | 3.540 | 2.124 | 0.556 | 0.135 | 19 |
| jd (combined) | 6.5 | 8/8 | 5.62 | 6.560 | 3.240 | 2.194 | 1.126 | 0.220 | 31 |
| bt | 7.5 | 8/8 | 4.62 | 6.150 | 3.540 | 2.030 | 0.580 | 0.299 | 42 |
| bt | 6.5 | 8/8 | 5.00 | 6.230 | 3.240 | 1.939 | 1.051 | 0.588 | 81 |
| bt | 6.0 | 8/8 | 5.38 | 5.940 | 3.100 | 1.879 | 0.961 | 0.510 | 71 |
| bt | 5.5 | 8/8 | 6.12 | 5.930 | 2.950 | 1.818 | 1.162 | 0.616 | 85 |
| bt | 5.0 | 8/8 | 6.12 | 5.730 | 2.780 | 1.739 | 1.211 | 0.627 | 86 |
| bt | 4.5 | 8/8 | 8.62 | 6.500 | 2.640 | 1.665 | 2.195 | 1.111 | 153 |
| bt | 4.0 | **3/8** | 13.0 | 8.860 | 2.490 | 1.590 | 4.780 | 2.421 | 400 |
| bt + sa_float + warm | 7.5 | 8/8 | 6.12 | 6.080 | 3.540 | 2.030 | 0.510 | 0.158 | 22 |
| bt + sa_float + warm | 6.5 | 8/8 | 5.88 | 6.100 | 3.240 | 1.939 | 0.921 | 0.332 | 47 |
| bt + sa_float + warm | 6.0 | 8/8 | 6.25 | 5.840 | 3.100 | 1.879 | 0.861 | 0.308 | 43 |
| bt + sa_float + warm | 5.5 | 8/8 | 6.75 | 5.790 | 2.950 | 1.818 | 1.022 | 0.335 | 47 |
| **bt + sa_float + warm** | **5.0** | 8/8 | 6.62 | **5.580** | 2.780 | 1.739 | 1.061 | 0.332 | 47 |
| bt + sa_float | 4.75 | 8/8 | 8.00 | 5.570 | 2.720 | 1.704 | 1.146 | 0.268 | 38 |
| bt + sa_float + warm | 4.5 | 8/8 | 9.75 | 6.000 | 2.640 | 1.665 | 1.695 | 0.476 | 67 |

Asymmetric (max_rounds 40):

| decoder | ratio | ok | rounds | KB | first | r1 | rest | verify | suspects | SW NACKs |
|---|---|---|---|---|---|---|---|---|---|---|
| bt | 5.0 | 8/8 | 3.62 | 3.610 | 2.950 | 0.632 | 0.028 | 0.004 | 0.5 | 0.25 |
| bt | 4.5 | 8/8 | 4.00 | 3.590 | 2.770 | 0.694 | 0.126 | 0.038 | 5.4 | 0 |
| bt | 4.0 | **0/8** | - | - | - | - | - | - | 1430 | 2.1 |
| bt (3.5, 3.0) | | not finished: killed after 4.0 went 0/8 at ~760 s per trial | | | | | | | | |
| bt + sa_float + warm | 5.0 | 8/8 | 3.75 | 3.610 | 2.950 | 0.632 | 0.028 | 0.002 | 0.2 | 0.25 |
| bt + sa_float + warm | 4.5 | 8/8 | 4.38 | 3.600 | 2.770 | 0.694 | 0.136 | 0.037 | 5.2 | 0 |
| bt + sa_float + warm | 4.0 | 8/8 | 9.12 | 3.820 | 2.660 | 0.758 | 0.402 | 0.197 | 27 | 2.1 |
| same, SW 1.12/1.5 | 4.0 | 8/8 | 5.12 | 3.790 | 2.630 | 0.758 | 0.402 | 0.197 | 27 | 0.12 |
| bt + sa_float + warm | 3.5 | 8/8 | 16.0 | 4.420 | 2.560 | 0.877 | 0.983 | 0.469 | 64 | 5.5 |
| bt + sa_float + warm | 3.0 | 8/8 | 30.8 | 7.170 | 2.420 | 1.055 | 3.695 | 1.104 | 151 | 10.3 |

The combined NOTES already show jd failing asym 4.5 (0/6), so 4.5 is reachable only with bt.

**SW re-tuning at higher load** (`sw_tune.jsonl`, written by `sw_tune.sh`; sw_only=1, seed 1, 24 instances):
- **Margins below 1.08 never pay.** They trade a few bits for many NACK rounds.
- **sym 5.0.** 1.08/1.5 is cheapest (2.795 KB, 0.54 NACKs). 1.12/1.5 costs +0.02 KB with 0.04
  NACKs.
- **asym 4.0.** 1.12/1.5 is both cheaper (2.632 vs 2.639 KB) and nearly NACK-free (0.12 vs 1.5).
- **asym <= 3.5: plane 1 hits the m <= n syndrome cap.** H(plane 1) is about 1 bit, so the code
  is capped at m = n rows and is not full rank. NACKs are then structural and independent of
  alpha: 5.5 at 3.5 for alpha 1.08, 1.16 and 1.12/1.8 alike. Sending such a plane raw would
  remove them. This was not implemented, because it would not rescue asym (see below).

**Other knobs** (small scale n=20000, dA=dB=200, 20 trials, seed 1; the raw rows, explore.jsonl, are not kept, and every conclusion with its numbers is below):
- **bt_margin 2 / 3 / 4 / 8: identical.** In mod-8 views the reversal costs are tens of nats, so
  the margin does not bind.
- **Stricter commits hurt.** Margin 15 / 25 and BP floors -4 / -2 / 0 give 1.31-1.57 KB and up to
  0/20, because held-back elements cost rounds.
- **bt_mode=1** (margin AND BP LLR > 1) gives 12/20 at 5.5 and 0/20 at 5.0. Margin-only
  (bt_mode=2) is essential, as in backtrack.
- **bt_dfs=0** is slightly worse at 5.0 (1.27 vs 1.23 KB).

## Final runs (seeds 7, 13, 424242; `results.jsonl`, `final.sh`, `final_sw.sh`)

| tag | seed | ratio | ok | silent | rounds | KB | first | r1 | rest | verify | suspects | SW NACKs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sym_combined | 7 | 7.5 | 8/8 | 0 | 4.50 | 6.200 | 3.530 | 2.116 | 0.554 | 0.154 | 21.9 | 0.12 |
| sym_combined | 13 | 7.5 | 8/8 | 0 | 4.88 | 6.200 | 3.550 | 2.131 | 0.519 | 0.114 | 16.2 | 0.38 |
| sym_combined | 424242 | 7.5 | 8/8 | 0 | 4.50 | 6.200 | 3.530 | 2.109 | 0.561 | 0.157 | 22.2 | 0.00 |
| sym_btp | 7 | 5.0 | 8/8 | 0 | 7.12 | 5.610 | 2.790 | 1.743 | 1.077 | 0.337 | 47.5 | 0.50 |
| sym_btp | 13 | 5.0 | 8/8 | 0 | 6.75 | 5.510 | 2.790 | 1.739 | 0.981 | 0.271 | 38.5 | 0.38 |
| sym_btp | 424242 | 5.0 | 8/8 | 0 | 8.62 | 5.630 | 2.820 | 1.735 | 1.075 | 0.370 | 52.1 | 1.25 |
| sym_btp_sw112 | 7 | 5.0 | 8/8 | 0 | 6.62 | 5.640 | 2.820 | 1.743 | 1.077 | 0.337 | 47.5 | 0.25 |
| sym_btp_sw112 | 13 | 5.0 | 8/8 | 0 | 6.00 | 5.530 | 2.820 | 1.739 | 0.971 | 0.271 | 38.5 | 0.00 |
| sym_btp_sw112 | 424242 | 5.0 | 8/8 | 0 | 6.12 | 5.620 | 2.820 | 1.735 | 1.065 | 0.370 | 52.1 | 0.00 |
| sym_btp_r55 | 7 / 13 / 424242 | 5.5 | 24/24 | 0 | 6.50 / 6.00 / 6.25 | 5.79 / 5.78 / 5.63 | 2.95 | 1.82 | 0.97 | 0.32 | 46 | 0.12 |
| sym_bt_nofloat | 7 / 13 / 424242 | 5.0 | 24/24 | 0 | 6.75 / 6.50 / 8.25 | 5.77 / 5.68 / 5.76 | 2.80 | 1.74 | 1.20 | 0.62 | 86 | 0.71 |
| asym_combined | 7 | 5.0 | 8/8 | 0 | 3.50 | 3.610 | 2.950 | 0.631 | 0.028 | 0.000 | 0.0 | 0.25 |
| asym_combined | 13 | 5.0 | 8/8 | 0 | 3.50 | 3.610 | 2.940 | 0.632 | 0.038 | 0.003 | 0.4 | 0.12 |
| asym_combined | 424242 | 5.0 | 8/8 | 0 | 3.38 | 3.600 | 2.940 | 0.631 | 0.029 | 0.002 | 0.2 | 0.12 |
| asym_btp | 7 | 4.5 | 8/8 | 0 | 4.88 | 3.590 | 2.780 | 0.692 | 0.118 | 0.027 | 3.9 | 0.38 |
| asym_btp | 13 | 4.5 | 8/8 | 0 | 5.62 | 3.580 | 2.790 | 0.678 | 0.112 | 0.026 | 3.6 | 0.62 |
| asym_btp | 424242 | 4.5 | 8/8 | 0 | 5.88 | 3.620 | 2.800 | 0.693 | 0.127 | 0.036 | 5.1 | 0.75 |

Notes on the table:
- **combined's own numbers are reproduced.** The combined rows give 6.20 / 6.20 / 6.20 and
  3.61 / 3.61 / 3.60, as in combined/NOTES.md.
- **Earlier binaries give the same numbers.** `sym_btw` and `asym_btw` (sa_float + warm) were
  run before the progress-rule fix and are identical to `sym_btp` / `asym_btp`, so the fix never
  triggered at full scale. `sym_bt` (sa_float, no warm start) differs only slightly: 5.580 KB in
  7.46 rounds, against 5.583 KB in 7.50 rounds.
- **Checks on every full-scale combined_bt row:**
  - `missed_total` = 0, `sa_mismatch` = 0 and `hash_detected` = 0.
  - **The overflow list was actually used at ratio 5.0 / 5.5 sym.** max S_A reached 8, and the
    list carried 1 row (seed 7), which the mod-8 view alone would have read as an empty row.
  - `continued` = 0.

**Per-message breakdown** (sym_btp, mean of 3 seeds, KB per run):
- **first message 2.80:**
  - plane 0 raw: 1.25;
  - plane 1: 1.13;
  - plane 2: 0.42.
- **r1: 1.74.**
- **r2: 0.48.** This includes Alice's answer bits and the overflow list.
- **verification: 0.33.** This is all suspect hashes, counts and answers: 0.25 rides on r3 (Bob's
  second turn, which flags Alice's mirrors) and 0.06 on the end game. The pairs found per run were
  31-40.
- **r3+ residuals: ~0.23** (r3 0.17, r4 0.05, rare r5-r6 0.02).
- **set hashes: 0.016.**
- **total: 5.58.**

## Small-scale stress (n=20000, dA=dB=200, 64 trials per row; `stress.jsonl`, written by `stress.sh`, `stress2.sh` and `stress_diag.sh`)

| config | ratio | seed | ok | detected | silent | missed pairs | max S_A | rounds | KB |
|---|---|---|---|---|---|---|---|---|---|
| **bt + sa_float + warm (final binary)** | 5.0 | 5 | 62/64 | 2 | 0 | 0 | 7 | 8.84 | 1.200 |
| **same** | 5.0 | 6 | 63/64 | 1 | 0 | 0 | 7 | 8.44 | 1.200 |
| same, max_rounds 20 | 5.0 | 5 | 64/64 | 0 | 0 | 0 | 7 | 9.00 | 1.230 |
| same, max_rounds 20 | 5.0 | 6 | 63/64 | 1 | 0 | 0 | 7 | 8.44 | 1.200 |
| bt + warm, no float | 5.0 | 5 | 64/64 | 0 | 0 | 0 | 7 | 7.94 | 1.240 |
| bt + warm, no float | 5.0 | 6 | 63/64 | 1 | 0 | 0 | 7 | 7.70 | 1.230 |
| (before the progress-rule fix) bt + sa_float + warm | 5.0 | 5 | 60/64 | 4 | 0 | 0 | 7 | 8.60 | 1.200 |
| **bt + sa_float + warm** | **5.5** | 5 | **64/64** | 0 | 0 | 0 | 7 | 7.72 | 1.210 |
| **bt + sa_float + warm** | **5.5** | 6 | **64/64** | 0 | 0 | 0 | 8 | 7.89 | 1.220 |
| combined (jd) | 7.5 | 5 | 64/64 | 0 | 0 | 0 | 5 | 5.48 | 1.320 |
| combined (jd) | 7.5 | 6 | 64/64 | 0 | 0 | 0 | 5 | 4.95 | 1.300 |

**Totals for the chosen setting:**
- **Ratio 5.0: 125/128 successes, 3 detected failures, 0 silent errors, 0 missed pairs** (Bob's
  containment rule never failed to flag a true pair).
- **Ratio 5.5: 128/128.**
- **Combined at 7.5: 128/128.**

**The failures, diagnosed with verbose=4** (two one-off diagnostic scripts that wrote no file; not kept):
- **Two were slow instances that hit max_rounds=10** while still converging; both pass with
  max_rounds=20.
- **One is a genuine finite-length decoding failure** (seed 6, trial 24). It fails with and
  without floating, and with 20 rounds. Alice's first decode makes 61 false commits, and the two
  decoders then bounce at about 100 false commits each for 20 rounds. That trial ends with a
  nonzero residual and 12-13 uncaught pairs, so it is a detected failure, not a silent one.

This is the same below-threshold overfit mode that backtrack and jointdec reported for stronger
search. **Ratio 5.0 is therefore at the edge.** 5.5 is the conservative choice: 5.73 KB at full
scale, still -0.47 KB vs combined.

## What worked, what did not

**Worked:**
- **bt on the mod-8 combined stack:** sym 6.20 to 5.58 KB (-10%), with the working ratio lowered
  from 7.5 to 5.0. Even at the same ratio 7.5, bt is slightly cheaper (6.15 vs 6.22 KB on seed 1),
  because r1 shrinks.
- **sa_float:** -0.15 KB at sym 5.0, by halving the suspects.
- **bt_warm:** needed for asym <= 4.0. It turns 0/8 into 8/8.
- **The overflow list** made the S_A check exact in the one regime where it mattered (S_A = 8 at
  higher load). There were 0 missed pairs everywhere.

**Did not work:**
- **The asymmetric case.** A lower ratio buys first-message bits, but they are lost again: r1 grows
  (Bob's 2000 elements leave more leftovers), and so do hallucination pairs, plane-1 NACKs and
  rounds. The best point is a tie (3.597 vs 3.607 KB). Asym 3.5 is 4.42 KB and 3.0 is 7.17 KB.
- **Going below sym 5.0.** At 4.5, suspects are 67-153 and rounds 9-10 (6.0-6.5 KB). At 4.0 the run
  fails.
- **Stricter commit rules** (larger margin, BP floor, bt_mode=1). They hold back true elements, and
  the extra rounds cost more than the hallucinations they prevent.
- **The 5.5 -> 2.6 KB first-message guess.** The cost per counter rises with load, so the
  measured value is 2.94 KB.

## Reproduce

```bash
# in WSL, from inside runs/ (binaries go to WSL /tmp/cs/<name>/sim). From Git Bash on the host,
# prefix each line with: MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu --
bash build.sh                           # combined_bt (+ combined if missing)
bash repro_check.sh                     # bt off == combined/sim.cpp (writes repro_check.log)
bash sweep.sh sym; bash sweep.sh asym   # bt (no float, no warm) sweep, seed 1 -> sweep.jsonl
bash sweep_warm.sh sym; bash sweep_warm.sh asym
bash sweep2.sh; bash sweep3.sh; bash sweep_asym_sw.sh "4.0 1.12 1.5"   # further sweep rows -> sweep.jsonl
bash sw_tune.sh sym 5.0; bash sw_tune.sh asym 4.5; bash sw_tune.sh asym 4.0   # SW re-tuning -> sw_tune.jsonl
bash final.sh 7 5.0 4.5 all             # combined + bt rows per seed (also 13, 424242) -> results.jsonl
bash final.sh 7 5.0 4.5 symp; bash final.sh 7 5.0 4.5 asymp; bash final_sw.sh
bash stress.sh 5.0 5; bash stress.sh 5.0 6; bash stress2.sh; bash stress.sh 5.5 5; bash stress.sh 5.5 6
bash stress_diag.sh                     # stress rows stress_bt_saf_nowarm, stress_bt_warm_nofloat, stress_bt_mr20
python3 ../summarize.py                 # all tables
```

Its printed output was saved as summary.txt, which is not kept (same tables as this note).

Fresh-seed re-runs (used in `../TWOWAY_REPORT.md`): from inside `verify/`, `bash verify.sh`
(seeds 31337 / 2718 / 555 -> `verify/results.jsonl`) and `bash robust.sh` (larger samples ->
`verify/robust.jsonl`).

Files. Code: `sim.cpp` (builds on `../combined/sim.cpp`, which `build.sh` also builds). Runners:
`runs/build.sh`, `runs/run.sh` (`bash run.sh <tag> <binary> args...`), `runs/sweep.sh`,
`runs/sweep_warm.sh`, `runs/sweep2.sh`, `runs/sweep3.sh`, `runs/sweep_asym_sw.sh`, `runs/sw_tune.sh`, `runs/final.sh`, `runs/final_sw.sh`, `runs/stress.sh`, `runs/stress2.sh`, `runs/stress_diag.sh`,
`runs/repro_check.sh`, `verify/verify.sh`, `verify/robust.sh`. Results: `runs/results.jsonl`,
`runs/sweep.jsonl`, `runs/stress.jsonl`, `runs/sw_tune.jsonl`, `runs/repro_check.log`, the
verbose traces `runs/diag_5.0.log`, `runs/diag_5.0_saf.log`, `runs/diag_asym_4.0.log` and
`runs/diag_asym_4.0_warm.log` (one-off runs; their command lines are not recorded), and
`verify/results.jsonl`, `verify/robust.jsonl`. Tools: `summarize.py`, `compare.py` (used by
`repro_check.sh`). Development runs, logs and duplicates were removed on 2026-11-23; their outcomes
are in the text.

Best commands:

```bash
# symmetric, fewest bytes: 5.58 KB, 7.5 rounds (sw_alpha=1.12: 5.60 KB, 6.25 rounds; ratio=5.5: 5.73 KB, 6.25 rounds)
sim n=100000 dA=1000 dB=1000 k=5 trials=8 matrix=uniform ratio=5.0 ctx=1 first=sw sethash=1 \
  sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 \
  sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1
# asymmetric: the same with dA=200 dB=2000 ratio=4.5 max_rounds=40 (3.60 KB; ties combined at 5.0)
```

## Caveats

- **The sample is small.** There are 8 trials per seed and 24 instances per final row. The
  small-scale stress gives 3/128 detected failures at ratio 5.0, so the full-scale 24/24 does not
  show a low failure rate at 5.0. Prefer 5.5 if robustness matters.
- **Tuning used seed 1 only:** ratio, sa_float, bt_warm and the SW margins. The SW 1.12 variant was
  chosen from `sw_tune.jsonl` on seed 1 before it was run on the evaluation seeds. The final seeds
  7 / 13 / 424242 are the same ones combined used, so neither side is fresh.
- **Rounds cost.** bt costs +1.6 to +2.9 rounds in the symmetric case, and SW NACKs (2 messages
  each) account for a large part of the spread between seeds.
- **Inherited conventions:**
  - both parties know dA and dB;
  - averages cover successful trials only;
  - the costlayer verdict ack is uncounted, and h(D_A) placement can add up to 1 uncounted message;
  - hash false-accepts are emulated against the truth;
  - the FINISHED rule is a simulator convention, which `deferred` now refines.
- **Not run:** paper scale (n = 1M), coupled matrices, and bt asym 3.5 / 3.0 without warm start
  (killed).
- **Line endings.** This directory's files were briefly written with CRLF by Windows Python
  mid-study. One stress batch failed on it and was rerun; everything was normalised to LF before
  any recorded run.
