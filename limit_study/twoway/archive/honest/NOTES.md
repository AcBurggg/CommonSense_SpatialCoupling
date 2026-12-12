# Round 4, lever "honest": honest accounting and scale robustness (`twoway/archive/honest/`)

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`, and the verifier's re-runs in `verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

This lever does not try to save bytes. It removes the conventions that flatter every earlier number
and reports what round3's best protocol really costs. It also runs that protocol at paper scale.

`sim.cpp` is round3/sim.cpp plus an opt-in honest driver (`honest=1`). With the new flags off it
reproduces round3 on every shared output field:
- seed 1, 2 trials, three configs (round3 sym, round3 asym, combined_bt k=5): 177 / 177 / 176 shared
  fields identical, `per_msg` traces included (`repro.jsonl`, `cmp.py`);
- seeds 7 / 13 / 424242, 8 trials, sym and asym: identical to round3's own `../round3/runs/final.jsonl` on all
  176 shared fields (`xcheck.py`).

## Bottom line

At n = 100000, honest accounting adds **+0.53 KB (+10%) symmetric and +0.48 KB (+15%)
asymmetric**. It also adds about 3 messages. Almost all of the byte overhead comes from not knowing
d = |A delta B|. The other conventions (verdict ack, hash placement, retries, counting Alice's first
message) cost about 8 bytes plus 2 messages.

| case (seeds 7/13/424242, 8 trials each) | round3 (flattering) | + honest accounting, oracle d | fully honest |
|---|---|---|---|
| symmetric, LB 2.02 KB | 5.090 KB = 2.52x LB, 7.79 rounds | 5.098 KB = 2.52x, 9.79 msgs | **5.616 KB = 2.78x, 10.67 msgs** |
| asymmetric, LB 2.03 KB | 3.312 KB = 1.63x LB, 4.58 rounds | 3.320 KB = 1.63x, 6.58 msgs | **3.795 KB = 1.87x, 8.17 msgs** |
| success | 24/24 each | 24/24 each | 24/24 each, 0 silent, 0 aborts, 0 retries |

Paper scale (n = 1M; seeds 7 and 13, 4 trials each, 8/8 everywhere, 0 silent):

| case | round3 accounting | fully honest | overhead |
|---|---|---|---|
| sym dA=dB=10000, LB 20.23 KB | 49.51 KB = **2.45x**, 7.88 rounds | 52.66 KB = **2.60x**, 12.88 msgs | +3.15 KB (+6.4%) |
| asym dA=2000 dB=20000, LB 20.35 KB | 32.44 KB = **1.59x**, 6.00 rounds | 34.59 KB = **1.70x**, 8.00 msgs | +2.15 KB (+6.6%) |

(The fully honest figures are the seed means of `h_KB` in the `paper_h_sym` and `paper_h_asy`
rows of `runs/results.jsonl`; the round3 figures come from the `paper_or_sym` and `paper_or_asy`
rows of the same file.)

The round3 protocol scales well: it is slightly better relative to LB at 10x the size, and it
succeeded on every trial. The honest overhead falls from +10-15% to about +6.5%.

Small-scale stress (2 x 64 trials, seeds 101 / 202), honest point:
- symmetric (n=20000, dA=dB=200): **128/128** final, 0 silent. 123/128 succeeded on the first
  attempt; 4 early aborts and 1 detected failure were retried and all succeeded. round3's point from
  the same binary on the same seeds scored 124/128 (4 detected, 0 silent).
- asymmetric (dA=40, dB=400): **128/128** final, 0 silent (3 aborts, all retried). round3's point
  scored 128/128.

## What was flattering, and what replaces it

| round3 convention | honest replacement | cost (sym, n=100k) |
|---|---|---|
| dA, dB known for free | Bob's pre-message: \|B\| + h(B) + a parity-strata estimator (PSE); Alice sizes l from dhat1 with a margin; Bob re-estimates d twice (plane 0, then y mod 8) and announces dhat2 in r1; early abort if l / dhat2 is too small | +0.52 KB, +1 msg |
| averages over successful trials; a detected failure costs nothing | detected failures and aborts are retried with a fresh matrix and seeds and a larger sketch; every attempt's bits and messages count; averages over ALL trials | 0 on the final seeds (no failures); 0.03 KB at small scale |
| verdict ack (~1 bit) uncounted | 1 bit + 1 message after the set-hash check | 1 bit, +1 msg |
| h(D_A) placement uncounted (<= 1 msg) | h(B) is also sent (64 bits, pre-message), so whoever sends the last message attaches its own h(D) and the receiver checks it; never an extra message | +64 bits |
| Alice's first message not counted as a round (`rounds` starts at r1) | counted | +1 msg |
| hash false accepts emulated | kept (2^-64 per check; the S_A suspect hashes are real hashes of real keys) | - |

`h_msgs` counts every message: the pre-message, each attempt's first message, SW NACK pairs,
residual and verification messages, and the verdict ack or abort. round3's `avg_rounds` leaves out
the first message and the ack. With oracle d the honest count is therefore exactly round3's + 2.

## Design

### (a) Estimating d and sizing the sketch

Each party knows its own set size. Exchanging the sizes gives delta = dB - dA = |B| - |A| exactly,
so only d = dA + dB has to be estimated.

1. **Pre-message (Bob to Alice): |B| (32 bits), h(B) (64 bits) and a PSE.**
   - Public hashes put each element in a level i (trailing zeros of h, so P(i) = 2^-(i+1)) and in
     one of m bins.
   - Bob sends the parity of his set in every (level, bin).
   - Alice XORs in her own parities. A bin is then odd with probability
     (1 - exp(-2 d P(i) / m)) / 2, and she takes the MLE of d over all levels.
   - The bits are entropy-coded with the public per-level model
     p_i = (1 - exp(-2 |B| P(i) / m)) / 2. Shallow levels cost about 1 bit per bin; deep, sparse
     levels cost almost nothing.
   - Measured (`estonly.jsonl`, 200 instances each):

     | m | 64 | 128 | 256 | 512 | 1024 |
     |---|---|---|---|---|---|
     | KB at n=100k | 0.12 | 0.21 | 0.38 | 0.69 | 1.23 |
     | KB at n=1M | 0.15 | 0.27 | 0.49 | 0.90 | 1.66 |
     | rms error of dhat1 | 16-18% | 12% | 8.5% | 5.8% | 3.7% |

     The error matches the Fisher bound, about 1/sqrt(0.55 m). Accuracy costs bits: sigma^2 is
     about 21 / bits.
   - The pre-message is the only part of the honest protocol whose cost does not scale with d:
     about m (log2(|B|/m) + 3.5) bits.
2. **Alice: l = ratio x dhat1 x est_margin.**
   - Her first-message header carries |A| and l (+56 bits).
   - Her SW syndrome rates use the model load of sw_dscale x dhat1 (see "What failed").
3. **Bob, after plane 0 (y mod 2):** the MLE of d from the parity plane, dhat_p0, has about 2%
   rms error. It sets his SW priors (Skellam model and sw_bp's pi). This costs nothing.
4. **Bob, after planes 1-2 (y mod 8):** the MLE of d from the aliased Skellam histogram, with delta
   known, has about 0.5-1.2% rms error.
   - dhat2 sets both decoders' d_own: the BP prior pi and the jd "exact" noise mass
     T = k d_own - sum w. It also sets the suspect-hash size.
   - Bob announces dhat2 in r1 (+20 bits).
   - If l / dhat2 < abort_ratio, Bob sends a 21-bit abort instead of r1, and the parties retry at
     l = max(1.2 l, ratio x dhat2). The retry needs no new pre-message.
5. **Sensitivity to the decoders' d prior is small.** With oracle d perturbed by +-3% (`d_err`),
   seed 1 cost 5.138 / 5.164 KB against 5.110 KB unperturbed, with the same success. dhat2 is
   accurate enough that the prior error does not matter.

### (b) Retries

`honest_trial` runs attempts until one ends without a detected failure, or `max_attempts` (4) is
reached. Detected failures are:
- a nonzero residual at max_rounds;
- a set-hash mismatch;
- an SW give-up (40 NACKs);
- an early abort.

Each retry uses:
- a fresh matrix (`salt`, mixed into the element-row hash; salt 0 is round3's matrix);
- fresh protocol seeds;
- l = max(1.2 x l_prev, ratio x dhat2).

All of each attempt's bits, plus its first message, count. The averages `h_KB` and `h_msgs` cover
all trials. A silent error ends the trial as a failure, since the parties cannot see it, and is
reported separately.

### (c) End of protocol

h(A) rides on Alice's first message and h(B) on Bob's pre-message. The sender of the last message
knows that it is the last: Bob's final message with no suspects, or Alice's answer message. That
sender attaches its h(D) (64 bits, the same cost as round3's h(D_A)). The receiver checks
h(own set) - h(own D) + h(their D) == h(their set) and sends a 1-bit verdict (+1 message). After a
nonzero-residual failure both parties already know the outcome, so no ack is charged.

### Honesty audit of the new code

- Beliefs used inside the protocol are dhat1 (Alice's rates and l), dhat_p0 (Bob's SW priors) and
  dhat2 (decoders and hash sizing).
- Alice's dhat1 uses only her own set, Bob's parities and |B|.
- delta uses only |A| and |B|.
- dhat_p0 uses y mod 2, which Bob holds after plane 0; dhat2 uses y mod 8, which he holds after the
  SW decode.
- The pool size uses |A|, which is in the header.
- The true dA and dB are still used to build the instance and for the ground-truth success check.
  They are not used anywhere else under `honest=1 est=1`.

## Operating points (tuned on seed 1 only)

Oracle cost curve (seed 1, 8 trials, honest accounting with oracle d; `curve.jsonl`):

| sym ratio | 5.5 | 5.75 | 6.0 | 6.5 | 7.0 | 7.5 | 8.0 |
|---|---|---|---|---|---|---|---|
| KB | 5.43 | 5.15 | 5.11 | 5.17 | 5.28 | 5.38 | 5.57 |
| msgs | 12.0 | 9.1 | 9.1 | 9.1 | 9.4 | 9.5 | 9.25 |

| asym ratio | 4.5 | 5.0 | 5.5 | 6.0 | 6.5 | 7.0 |
|---|---|---|---|---|---|---|
| KB | 3.17 | 3.41 | 3.30 | 3.49 | 3.66 | 3.80 |
| msgs | 10.25 | 8.75 | 5.75 | 7.0 | 7.25 | 6.75 |

The symmetric curve is flat from 5.75 to 6.5 and steep below 5.75. So an underestimate of d costs
far more than an overestimate, and the margin should be skewed upward. `model.py` combines the curve
with the PSE error to compute the expected cost of each (m, margin, abort) and picks m=128 for both
cases. The candidates were then run on seed 1 with 16 trials (rows `t1_*`, `t2_*`, `t3_*` of
`runs/results.jsonl`; the separate tune.jsonl and the scripts tune1-3.sh are not kept):

| case | m | est_margin | abort_ratio | sw_dscale | KB (all trials) | msgs | aborts |
|---|---|---|---|---|---|---|---|
| sym | 128 | 1.15 | 5.5 | 1.0 | 5.570 | 12.19 | 0 |
| sym | 128 | 1.15 | 5.5 | **1.1** | **5.617** | **9.81** | 0 |
| sym | 128 | 1.15 | 5.5 | 1.2 | 5.706 | 9.44 | 0 |
| sym | 256 | 1.10 | 5.5 | 1.0 | 5.676 | 12.38 | 0 |
| sym | 128 | 1.05 | 5.5 | 1.1 | 5.662 | 10.19 | 1 |
| sym | 128 | 1.10 | 5.5 | 1.1 | 5.687 | 10.31 | 1 |
| asym | 128 | 1.025 | 4.5 | 1.0 | 3.729 | 13.06 | 0 |
| asym | 128 | 1.025 | 4.5 | **1.1** | **3.763** | **8.69** | 0 |
| asym | 128 | 1.025 | 4.5 | 1.2 / 1.3 | 3.845 / 3.933 | 7.44 / 7.06 | 0 |
| asym | 128 | 0.975 | 4.5 | 1.1 | 3.873 | 9.06 | 1 |
| asym | 128 | 1.075 | 4.5 | 1.1 | 3.838 | 7.88 | 0 |
| asym | 128 | 1.05 | 4.75 | 1.0 | 3.974 | 13.81 | 1 |

Chosen settings:
- symmetric: `est_m=128 est_margin=1.15 abort_ratio=5.5 sw_dscale=1.1`;
- asymmetric: `est_m=128 est_margin=1.025 abort_ratio=4.5 sw_dscale=1.1`.

The paper-scale settings were not tuned there, because it was too slow. They were picked with
`model_paper.py`, which assumes the n=100k curve scales linearly with d. At n=1M a larger PSE pays
off, because its cost does not grow with d while the margin cost does:
- symmetric: `est_m=512 est_margin=1.06 abort_ratio=5.5 sw_dscale=1.05`;
- asymmetric: `est_m=512 est_margin=1.0 abort_ratio=4.5 sw_dscale=1.05`.

## Results: final seeds 7 / 13 / 424242 (8 trials each)

KB is `avg_first_all_KB + avg_r1_KB + avg_rest_KB` for the round3 view and `h_KB` for honest.

| config | seed 7 | seed 13 | seed 424242 | mean KB | x LB | rounds / msgs | success |
|---|---|---|---|---|---|---|---|
| round3 sym (flags off) | 5.043 | 5.150 | 5.077 | 5.090 | 2.52 | 7.79 rounds | 24/24 |
| sym, honest accounting, oracle d | 5.052 | 5.158 | 5.085 | 5.098 | 2.52 | 9.79 msgs | 24/24 |
| **sym, fully honest** | 5.542 | 5.781 | 5.526 | **5.616** | **2.78** | **10.67 msgs** | 24/24, 0 silent |
| round3 asym (flags off) | 3.315 | 3.311 | 3.311 | 3.312 | 1.63 | 4.58 rounds | 24/24 |
| asym, honest accounting, oracle d | 3.322 | 3.319 | 3.320 | 3.320 | 1.63 | 6.58 msgs | 24/24 |
| **asym, fully honest** | 3.695 | 3.868 | 3.824 | **3.795** | **1.87** | **8.17 msgs** | 24/24, 0 silent |

The rms error of dhat1 was 8-15% per seed, and of dhat2 0.5-1.2%. The mean effective ratio l/d was
6.60-7.13 (sym) and 5.47-5.90 (asym).

Per-message breakdown (KB, means over the 24 trials; "rest" = later residuals + verification +
set hashes + final message):

| part | round3 sym | honest sym | round3 asym | honest asym |
|---|---|---|---|---|
| pre-message (PSE + \|B\| + h(B)) | 0 | 0.215 | 0 | 0.215 |
| first message (incl. NACKs, +56-bit header) | 2.735 | 3.080 | 2.703 | 2.885 |
| r1 (incl. 20-bit dhat2) | 1.533 | 1.631 | 0.551 | 0.554 |
| r2 | 0.377 | 0.333 | 0.028 | 0.064 |
| rest | 0.445 | 0.356 | 0.031 | 0.077 |
| verdict ack / aborts | 0 | 0.0001 | 0 | 0.0001 |
| wasted by failed attempts | 0 | 0 | 0 | 0 |
| **total** | **5.090** | **5.616** | **3.312** | **3.795** |

Where the +0.53 KB (sym) goes:
- 0.215 KB is the PSE;
- about 0.35 KB is the first message being sized and rated for an uncertain d (est_margin 1.15 plus
  sw_dscale 1.1; the mean ratio was 6.8 instead of 6.0);
- about 0.1 KB is r1 growing with l;
- later messages shrink by about 0.13 KB, because the sketch is lighter.

The message count rises by 2.9:
- +1 pre-message, +1 first message, +1 verdict;
- about -0.1 from fewer SW NACK pairs, because sw_dscale over-provisions plane 1/2 syndromes.

## Results: small-scale stress (2 x 64 trials, seeds 101 / 202)

| config | final success | silent | first-attempt fails (aborts + detected) | KB (all trials) | msgs |
|---|---|---|---|---|---|
| round3 sym (n=20000, dA=dB=200) | 124/128 | 0 | 4 detected (no retry in round3) | 1.111 (successful only) | 8.02 rounds |
| **honest sym** | **128/128** | 0 | 4 aborts + 1 detected, all retried OK | 1.359 | 10.04 |
| round3 asym (dA=40, dB=400) | 128/128 | 0 | 0 | 0.706 | 5.17 rounds |
| **honest asym** | **128/128** | 0 | 3 aborts, retried OK | 0.954 | 8.86 |

At this scale the fixed-size PSE (0.179 KB) is 13% of the bytes. The honest overhead is therefore
+22% (sym) and +35% (asym). Retries cost 0.031 KB (sym) and 0.013 KB (asym) on average.

## Results: paper scale

Setup: n=1000000, k=4, round3's command (sym ratio 6.0; asym ratio 5.5, sw_alpha2 0.8,
max_rounds 40), seeds 7 and 13, 4 trials each.
- One trial takes about 3.5 minutes on 1 thread (90-200 s per instance in the batches, under load)
  and 270 MB, so 4 trials per seed is the most that fit.
- `or` = `honest=1 est=0`. Its round3-view fields are exactly round3's accounting.
- `h` = fully honest, with the model-chosen PHSYM / PHASY points (m=512).
- The single timing trial (seed 7; row `paper1_sym_oracle` of `runs/results.jsonl`, its own file
  paper1.jsonl is not kept) gave 49.78 KB.

| config | seed 7 | seed 13 | mean KB | x LB | rounds / msgs | success |
|---|---|---|---|---|---|---|
| sym, round3 accounting | 49.62 | 49.39 | 49.51 | 2.447 | 7.88 rounds | 8/8 |
| sym, honest accounting, oracle d | 49.63 | 49.40 | 49.51 | 2.447 | 9.88 msgs | 8/8 |
| **sym, fully honest** | 53.33 | 51.99 | **52.66** | **2.603** | **12.88 msgs** | 8/8, 0 silent, 0 aborts |
| asym, round3 accounting | 32.45 | 32.44 | 32.44 | 1.594 | 6.00 rounds | 8/8 |
| asym, honest accounting, oracle d | 32.46 | 32.44 | 32.45 | 1.594 | 8.00 msgs | 8/8 |
| **asym, fully honest** | 34.51 | 34.68 | **34.59** | **1.700** | **8.00 msgs** | 8/8, 0 silent, 0 aborts |

Breakdown (KB):

| part | round3 sym | honest sym | round3 asym | honest asym |
|---|---|---|---|---|
| pre-message (PSE m=512 + \|B\| + h(B)) | 0 | 0.901 | 0 | 0.902 |
| first message | 27.07 | 29.46 | 26.82 | 28.03 |
| r1 | 15.20 | 15.70 | 5.38 | 5.41 |
| r2 | 3.62 | 3.43 | 0.146 | 0.158 |
| rest (verification about 1.45 KB for 190 suspects in sym) | 3.62 | 3.18 | 0.098 | 0.092 |
| **total** | **49.51** | **52.66** | **32.44** | **34.59** |

At paper scale:
- the PSE error was 1.5-8% (m=512) and dhat2's error 0.2-0.4%;
- the effective ratio was 6.41-6.43 (sym) and 5.61-5.65 (asym).

**The +3 messages in sym come from SW NACKs.** On seed 7 every instance needed 2.5 plane-1
increments (5 extra messages) even though Alice over-estimated d. A diagnostic at n=100k
(rows `d1_*` of `runs/results.jsonl`; its own file diag.jsonl is not kept) shows that this is not caused by the estimate:
- with oracle d at ratio 6.41, the code still NACKs 0.38 times per instance;
- with the honest point it NACKs 0.75 times, and sw_p0=0 or 1 makes no difference.

round3's SW margin (sw_alpha 1.06) was tuned for load 4/6. When honest sizing lowers the load, the
needed syndrome overhead grows and plane 1 runs short. A load-dependent alpha, or sw_dscale 1.1-1.2
at paper scale, would remove most of it, but this was not rerun at n=1M.

## What worked

- **Two free refinements of d are the key.** The first sketch already pins d down: the parity plane
  to about 2%, and y mod 8 to about 0.5-1%. So only the sizing of l needs the pre-message, and the
  decoders, Bob's SW priors and the hash sizes run on near-exact d. With dhat2 the decoders behave
  as with oracle d.
- **The early abort** turns a too-small sketch, which is the one estimator error the decoders cannot
  absorb, into a cheap, detected retry. It wastes one first message (about 2.6 KB at n=100k)
  instead of a full failing run.
- **The verdict ack and hash placement are almost free once h(B) is also sent.** Whoever sends the
  last message attaches its h(D), so no extra message is ever needed for the hash.

## What failed, or cost more than expected (negative results)

- **The PSE is expensive at n=100k.** Its accuracy costs bits linearly (sigma^2 is about 21/bits),
  and the levels where Bob's parities are incompressible span log2(|B|/m) levels. Every level is
  needed, because d is unknown. The best m (128) leaves 12% rms error, so the margin must be large.
- **The SW rates suffer from Alice's error in d.** With sw_dscale=1, an underestimate of d makes
  Alice's plane-1/2 syndromes too short. Bob then NACKs: about 1.4 increments (sym) and 3
  increments (asym) on average, each one 2 messages. Rounds jumped by about 2 (sym) and 6 (asym).
  sw_dscale=1.1 fixes most of it for +0.05 KB (sym) and +0.03 KB (asym).
- **A smaller sizing margin does not pay.** est_margin 1.05 and 1.10 were cheaper per successful
  attempt (5.26-5.27 KB in the round3 view against 5.39). But one trial in 16 aborted, and its
  wasted first message (+0.16 KB averaged) more than ate the saving. The cost curve is asymmetric:
  flat above ratio 6, a cliff below 5.75.
- **round3's SW code is tuned to one load.** Any shift in the effective ratio, which honest sizing
  always causes, costs NACK round trips even with exact d. At paper scale, seed 7 paid 5 messages
  per instance (see the paper section; the diagnostic script diag1.sh is not kept).
- **Asymmetric is relatively worse (+15%).** Its oracle curve rises about 0.3 KB per ratio unit
  above 5.5, so oversizing is expensive there. The fixed 0.215 KB of the PSE is also 6.5% of a
  3.3 KB protocol.

## Caveats

- The final-seed honest rows had no aborts or retries (0/48). The retry overhead at n=100k therefore
  rests on the seed-1 tuning runs (1 abort in 16 at margins 1.05-1.10) and on the stress runs.
- At 8 trials per seed, the spread of the PSE error dominates the per-seed variance
  (5.53-5.78 KB sym).
- The paper-scale operating points were chosen with a model, not tuned. Paper-scale trial counts
  are small (see that section).
- The set hash's 2^-64 false accept is still emulated with ground truth. The S_A suspect hashes are
  real.
- Retries resend h(A) with every attempt (64 bits each), which is conservative. A retry reuses
  dhat2 from the failed attempt when one exists.
- An abort right after plane 0 would waste about half as much, but it costs 1 extra message on
  every run. It is not implemented.

## Reproduce

All scripts run in WSL, from inside `runs/`, for example `bash final.sh`; they find the study
folder from their own location.

- **Code:** `sim.cpp`.
- **Runners** (`runs/`):
  - `build.sh` builds `/tmp/cs/honest/sim` (and round3's binary, if missing).
  - `env.sh` holds the base commands and the operating points HSYM, HASY, PHSYM and PHASY;
    `one.sh` runs one tagged row.
  - `repro.sh` writes the flags-off reproduction rows on seed 1 (`repro.jsonl`).
  - `curve.sh` and `estonly.sh` are the seed-1 planning runs (`curve.jsonl`, `estonly.jsonl`).
    The operating-point tuning scripts tune1-3.sh and the diagnostic diag1.sh are not kept; the
    rows they wrote are in `results.jsonl` (tags `t1_`, `t2_`, `t3_`, `d1_`).
  - `final.sh` (seeds 7 / 13 / 424242), `stress.sh` and `paper.sh` produce the numbers above.
  - Verifier: `verify/run.sh`, `verify/run2.sh`, `verify/run3.sh` (`verify/results.jsonl`,
    means by `verify/agg.py`).
- **Results** (`runs/`): `results.jsonl` holds the final, stress, paper, tuning and diagnostic
  rows; `curve.jsonl`, `estonly.jsonl` and `repro.jsonl` are kept as well, because the tools
  read them.
- **Tools**, run from inside `runs/`: `python ../agg.py` builds the tables from `results.jsonl`;
  `python ../cmp.py repro.jsonl` checks the seed-1 reproduction; `python ../xcheck.py` checks
  the final rows against `../../round3/runs/final.jsonl`; `python ../model.py` and
  `python ../model_paper.py` are the planning models; `summ.py` prints one row.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the separate tuning, diagnostic and timing files (not kept; their rows are
  in `results.jsonl`).

Fully honest symmetric command:

    sim n=100000 dA=1000 dB=1000 k=4 ratio=6.0 trials=8 matrix=uniform ctx=1 first=sw sethash=1 \
      sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 \
      sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 \
      sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1 \
      honest=1 est=1 est_m=128 est_margin=1.15 abort_ratio=5.5 sw_dscale=1.1

Asymmetric: the same command with `dA=200 dB=2000 ratio=5.5 sw_alpha2=0.8 max_rounds=40
est_margin=1.025 abort_ratio=4.5`. For honest accounting with oracle d, use `honest=1 est=0`. The
honest JSON keys follow `"variant4":"honest"` (`h_KB`, `h_msgs`, `h_*_KB` breakdown, `h_success`,
`h_silent`, `h_aborts`, `h_retried`, `h_d1_rms` and so on). The older keys describe each trial's
first attempt.
