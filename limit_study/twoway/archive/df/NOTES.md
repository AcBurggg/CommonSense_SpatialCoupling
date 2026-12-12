# twoway/archive/df: decode-then-forward for two-way SetX

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`, and the fresh-seed re-runs in `../verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`; development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

Code: `sim.cpp` (copy of `../round4/sim.cpp` plus opt-in flags). Results: `*.jsonl` in `runs/`. Every number
below comes from those files; `summ.py` prints them (`bash summ.sh final.jsonl stress.jsonl`).

## Bottom line

- **The targets are not met.** Symmetric DF reaches **5.24 KB (2.59x LB) in 6.6 messages** on fresh
  seeds, against round4's 5.06 KB in 7.75 messages (6.75 rounds + Alice's first message). DF trades
  about +0.2 KB for about -1.1 messages. It **dominates round4's "<= 6 rounds" point**, which costs
  5.35 KB in 6.88 messages.
- **Asymmetric DF is cheaper when it works, but it is not robust.** When it succeeds it costs
  2.99-3.13 KB (1.47-1.54x LB), under round4's 3.20 KB. It succeeds on only 5/16 fresh-seed trials.
  The failures are all *detected* stalls (0 silent): Alice's stage-2 decode keeps a stuck set of 1-6
  elements, and the residual ping-pong cannot remove it because it adds no new information.
- **Lever A (plane-0 coding) works** where it should. At k=3, ratio 10 the first message drops from
  3.63 KB (raw plane 0) to 3.23 KB (no-NACK rates), against first_ideal 2.84 KB. The coded plane 0
  costs 0.106 bits/counter above its entropy (0.85 vs 0.77). At k=4, ratio 6.125 plane 0 is
  near-uniform (H = 0.95), and the 0.97 rule then sends it raw, so there is no gain there, as
  irregular/ predicted.
- **Lever B (re-sized message 2) fails on bytes.** Message 2 needs about 7 rows per unknown at k2=4
  before Alice decodes completely. At that size it costs 1.57 KB, which is more than round4's r1
  (1.55 KB). Fold is worse: it inherits the cancellations (0/3 at 6.5 and 7.5).
- `df=0 sw_p0code=0` reproduces round4 field for field (see Repro).

## What was built (all opt-in)

- `sw_p0code=1 [sw_alpha0=a]`: plane 0 of the SW first message becomes an LDPC syndrome. The prior
  for plane 0 is the Skellam parity from Bob's model, and the LDPC profile is plane 1's. If
  alpha*H0 >= 0.97, the plane goes raw instead (1 flag bit). Under honest est=1, Bob's plane-0
  d re-estimate runs after plane 0 is decoded.
- `df=1`: decode-then-forward after Bob's first decode. Stage 1 is unchanged (round4 SW first
  message + bt decode). Stage 2 is a new two-way instance on A vs I_B = B \ xB:
  - **M2 (Bob to Alice).**
    - `df_m2=fresh`: an SW sketch (multilevel LDPC, Alice's side information M2 A, `df_sw_*`
      rates, `sw_bp` element BP) of I_B on a fresh matrix with `l2 = df_r2*(a + fhat) + 32` rows,
      degree `df_k2`.
    - `df_m2=fold`: Bob's residual r1 folded onto l2 rows, rANS/ctx coded. A built-in check
      confirms Alice's view is exactly the fold.
    - Header: mhat, fhat (24 bits).
  - **Alice** decodes with bt and sends her stage-2 residual (ctx/rANS coders). The message also
    carries mhat' (12 bits), h(I_A) (64 bits), her overflow list on M and her pool size.
  - **Bob** decodes his misses (bt). `df_bpw=1` gives his stage-2 candidates a per-element prior from
    his own stage-1 BP evidence (`vprior`, new; an empty vprior leaves the decoder unchanged).
  - Further residual messages are sent only if the stage-2 residual is not zero.
  - **End: a split containment check.**
    - Bob checks his stage-1 commits against S_A = M D_A, which he computes as
      (M1_A - M I_A) mod 8 plus the overflow list.
    - Alice checks her commits against M2 X_bo (Bob's stage-2 commits), which she computes exactly
      once the residual is zero: M2 X_bo = M2 D_A - y2.
    - Both pools are exact. Suspects go as hashes (round4's sizing, 1e-10 per batch) and are
      answered with 1 bit each.
    - Messages: Bob's "zero + suspects", then Alice's "answers + her suspects" if there are any,
      then Bob's answers if Alice had suspects.
- `df_fcal`: Bob's estimate of his false commits, `fhat = fcal*(b - |xB|)` (a public calibration,
  default 0.4). `mhat = (b - |xB|) + fhat`.
- `df_pq`: Bob pre-queries his likely pairs inside M2 (see the negative results).
- `df_msgs` counts every message, including Alice's first and the SW NACK pairs. `avg_rounds`
  (= df_msgs - 1) is round4's convention.

## Repro (required sanity): `check_repro.sh` -> `repro.jsonl`

Each case ran the round4 binary and the df binary with identical arguments, and the two output lines
were compared character for character, with avg_secs removed. **All four cases are IDENTICAL:**

| case | fields compared | success | KB | rounds | h_KB |
|---|---|---|---|---|---|
| sym, seed 1, 3 trials, trace=1 | 284 | 3 | 5.13 | 6.00 | - |
| asym (mix r4.5), seed 1, 3 trials, trace=1 | 257 | 3 | 3.19 | 5.67 | - |
| honest sym, seed 1, 3 trials | 244 | 3 | 5.31 | 7.33 | 5.530 |
| small sym (n=20000), seed 5, 12 trials | 199 | 12 | 1.08 | 6.75 | - |

The trace=1 rows include the per-message breakdown.

## Development (seed 1, 3 trials each; the sweep files sweep1-4.jsonl and swscan.jsonl are not kept, the tables below are their record)

First-message SW rates at k=3, ratio 10, sw_only (swscan.jsonl, not kept; seed 2, 12 trials). The chosen
rates are also in `env.sh` (SYMDF):

| a0 / a1 / sw_bp | first KB | NACK pairs | note |
|---|---|---|---|
| raw plane 0 (round4) | 3.63 | - | peek2_r4: 3.56 at seed 5 |
| 1.04 / 1.06 / 2 | 3.125 | 1.75 | plane 1 NACKs regardless of a1 up to 1.14 |
| 1.08 / 1.14 / 2 | 3.220 | 1.08 | |
| **1.10 / 1.20 / 3** | **3.229** | **0.00** | used. first_ideal = 2.84 |

Stage 2 (k=3, ratio 10 first message; Bob misses 85 and makes 17 false commits per trial):

| config | ok | KB | msgs | M2 | M3 | ver | Alice first stage-2 decode tp/fp/miss |
|---|---|---|---|---|---|---|---|
| df_bpw=0 (no stage-1 prior for Bob), k=4 r6.125 first | 0/3 | - | stall | - | - | - | 862/76/195. Bob mirrors her false commits, and the pairs cascade |
| k2=3, r2 5.5 / 6.5 / 7.5 | 0/3 each | - | stall | | | | 964/4/53, 957/7/60, 890/44/127 |
| k2=4, r2 5.5 | 0/3 | - | stall | | | | 989/5/28 |
| k2=4, r2 6.5 (old single check) | 3/3 | 5.42 | 11.7 | 1.48 | 0.32 | 0.35 | 984/19/32. 55 suspects: Bob's misses are correlated with D_A on M |
| k2=4, r2 7.5 (old check) | 3/3 | 5.35 | 11.0 | 1.62 | 0.28 | 0.26 | 1016/0/0 |
| k2=4, r2 7.5, split check, SW 1.10/1.20/bp3 | 3/3 | 5.26 | 5.67 | 1.63 | 0.28 | 0.10 | 1016/0/0, 16.7 suspects |
| **k2=4, r2 7.0, split check** | 3/3 | **5.19** | 5.67 | 1.57 | 0.27 | 0.10 | 1016/0/0 |
| fold, r2 6.5 / 7.5 | 0/3 each | - | stall | | | | 913/18/103, 835/62/182. Inherited cancellations |
| first message ratio 9 (k=3), r2 7.5 | 2/3 | 5.44 | 7.0 | 1.68 | 0.38 | 0.25 | more misses (131) and false commits (37) |
| asym, df_pq (llr -2) | 3/3 | 10.2 | 10 | 7.40 | | | 931 pre-queries (7.1 KB) |
| asym, r2 7.5, stage-2 SW 1.2 | 2/3 | 2.99 | 9.5 | 0.35 | 0.06 | 0.007 | 200/0/1. One stall |

(The negative "later" values printed by summ.py are an accounting display artefact: m3 includes its
hash and extras, while later excludes them. Totals are unaffected.)

## Final (fresh seeds 777 and 4242, never used for tuning; 8 trials each; `final.jsonl`)

Commands (with `FM`, `ASYM`, `HSYM`, `HASYM` from `env.sh`):

    SYMDF = n=100000 dA=1000 dB=1000 $FM sw_alpha2=1.0 bt_warm=0 float_prior=0.5 k=3 ratio=10 sw_p0code=1
            sw_alpha0=1.10 sw_alpha=1.20 sw_bp=3 df=1 df_bpw=1 df_k2=4 df_r2=7.0 df_sw_alpha=1.12 df_sw_alpha2=1.1
    ASYMDF = $ASYM sw_alpha=1.15 df=1 df_bpw=1 df_k2=4 df_r2=9 df_sw_alpha=1.3 df_sw_alpha2=1.3
    honest: append $HSYM / $HASYM (est=1, PSE pre-message, margins and aborts as in round4)

Flattering accounting (oracle d, mean over successes; msgs include Alice's first message; round4's
"rounds" = msgs - 1):

| case | seed | ok | detected | silent | KB | x LB | msgs | first | M2 | M3 | ver | hash |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sym DF | 777 | 8/8 | 0 | 0 | 5.22 | 2.58 | 6.50 | 3.238 | 1.565 | 0.269 | 0.121 | 0.020 |
| sym DF | 4242 | 8/8 | 0 | 0 | 5.26 | 2.60 | 6.75 | 3.229 | 1.573 | 0.285 | 0.143 | 0.022 |
| **sym DF mean** | | **16/16** | 0 | 0 | **5.24** | **2.59** | **6.63** | | | | | |
| asym DF | 777 | 1/8 | 7 | 0 | 3.11 | 1.53 | 8.00 | 2.615 | 0.419 | 0.072 | 0.001 | 0.016 |
| asym DF | 4242 | 4/8 | 4 | 0 | 3.13 | 1.54 | 10.25 | 2.615 | 0.400 | 0.066 | 0.008 | 0.026 |
| round4 sym (reference, ROUND4.md, other seeds) | | | | | 5.03-5.06 | 2.49-2.50 | 7.5-7.75 | 2.76 | r1 1.55 | | | |
| round4 sym <= 6 rounds | | | | | 5.35 | 2.65 | 6.88 | | | | | |
| round4 asym mix | | | | | 3.20 | 1.58 | 7.37 | | | | | |

Honest accounting (est=1: PSE pre-message, estimated d, retries charged, mean over ALL trials):

| case | seed | final ok | retried | silent | h_KB | x LB | h_msgs |
|---|---|---|---|---|---|---|---|
| sym DF | 777 | 8/8 | 0 | 0 | 5.729 | 2.83 | 8.12 |
| sym DF | 4242 | 8/8 | 1 | 0 | 6.378 | 3.15 | 11.00 |
| **sym DF mean** | | 16/16 | 1 | 0 | **6.05** | **3.0** | **9.56** |
| asym DF | 777 | 8/8 | 5 | 0 | 6.235 | 3.07 | 16.4 |
| asym DF | 4242 | 8/8 | 6 | 0 | 6.867 | 3.38 | 18.9 |
| round4 honest sym / asym mix (reference) | | | | | 5.60 / 3.60 | 2.77 / 1.77 | 10.25 / 10.75 |

- Honest sym: a single retry costs about +0.65 KB per trial on seed 4242. Without retries the
  honest DF is 5.73 KB in 8.1 messages (round4: 5.60 KB in 10.25).
- Honest asym is dominated by the stage-2 stalls (11 retries out of 16 trials).

Stress gate (n=20000, dA=dB=200, sym DF config, `stress.jsonl`):

| seed | ok | detected | silent | KB | msgs |
|---|---|---|---|---|---|
| 5 | 64/64 | 0 | 0 | 1.13 | 6.77 |
| 6 | 63/64 | 1 (stage-2 stall) | 0 | 1.13 | 7.38 |
| **total** | **127/128** | 1 | **0** | 1.13 (round4 stacked: 1.094) | 7.1 |

**Frontier (sym, flattering).**
- <= 5 messages: no reliable point. 2-3 of 8 runs end at 5 messages, but the mean is 6.6.
- About 6.6 messages: DF at 5.24 KB.
- 7.75 messages: round4 at 5.06 KB.
- The DF point dominates round4's <= 6-round point (5.35 KB, 6.88 messages).

## Why message 2 cannot be re-sized much (the main negative result)

A counting sketch of u unknowns at load lambda per row costs about `k H(lambda) / lambda` bits per
unknown:
- lambda = 0.33 (round4's r1, k=4): about 13 bits;
- lambda = 0.57 (DF's M2 at 7 rows per unknown): about 11 bits;
- lambda = 0.9 (4.5 rows per unknown): 7.8 bits, which is below the 8.1 bits of information per unknown.

bt needs lambda <= ~0.6 at k2=4 to decode Alice's ~1035 unknowns against ~85 noise elements. Below
that, a stuck set of 30-100 elements remains: BT's x explains their rows with other candidates (about
65 candidates per row). The residual ping-pong cannot fix this because it carries no new rows. So M2
costs 1.57 KB, against r1's 1.55 KB (r1clip + ctx exploit r1's sparsity).

The decode-then-forward gain in DF_NOTES (L_b + 2 L_a) assumes decoders that operate near the
information limit. This bt decoder needs about 1.4x the information per unknown, and at that overhead
a second sketch of the *same* unknowns is no cheaper than round4's residual.

## Other negative results

- **Bob's residual moments and BP posteriors both mis-estimate misses and false commits.**
  - Moments: the residual after a decode is explained away, so its variance is too small (mhat 70
    against 193 true).
  - BP posterior sums are far off: fhat 253 against 57 true, because bt commits by margin.
  - A public calibration `fhat = 0.4 (b - |xB|)` is within about 10 elements.
- **Without Bob's stage-1 prior (`df_bpw=0`) stage 2 diverges.** Bob mirrors Alice's false commits
  as "misses". Pairs then grow every round (Bob's false commits went 84 -> 283 in 6 messages).
- **The single containment check over all of Bob's commits costs 40-55 suspects.** Bob's misses
  are exactly the elements whose rows Alice's elements cover on M. Splitting the check (Bob: stage-1
  commits on M; Alice: hers on M2) brings this to the false-commit count (17-22).
- **df_pq (pre-queries in M2 so that 4 messages suffice) failed as built.**
  - With a plausible-miss LLR threshold of 2 or 0 it pre-queries nothing: a false commit's rows
    have -r1 = 0 wherever its swap partner is a miss.
  - At -2 it pre-queries 900+ elements in asym, about 7 KB.
  - A useful predictor would need the swap partner explicitly, for example from bt's reverse_gain
    ties.
- **Fold for M2: 0/6.** Bob's misses are the elements cancelled by Alice's elements, and folding
  keeps those collisions.
- **Messages are not <= 4.** Fresh seeds give 6.5-6.75 messages in sym. The breakdown:
  - 4 base messages: M1, M2, M3, Bob's zero + suspects;
  - +1 for Alice's answers (always: about 20 false commits per run);
  - about +1.5 from SW NACK pairs (stage 1 or stage 2).
  - The hist field shows 2-3 of 8 runs at 5 messages and the rest at >= 7.

## Best open ideas

1. **Incremental fresh rows instead of residual ping-pong when stage 2 stalls.** Bob would send
   l3 ~ 6 x (stuck set) new SW-coded rows of his current set estimate, and Alice would decode on the
   union of stage-2 blocks (one instance, per-block noise rates). This is what asym DF lacks: it
   stalls on 1-6 stuck elements and would then cost about 3.0-3.1 KB with high reliability.
2. **Pre-queries from bt's swap ties** (each false commit f has a near-tied miss t). Bob would query
   f's hash in M2, so Alice's answers ride on M3 and most runs end at 4 messages.
3. **SW rates that never NACK in stage 2** (about +2% of M2), worth about 1 message.
4. **A decoder closer to the information limit** (decimation / list search on the stuck sets). It is
   the only way M2 becomes cheaper than r1.

## Files

- Code: `sim.cpp`, and `df_probe.cpp` (one-shot decode probe, `DF_NOTES.md` section 2). `env.sh` builds it into `/tmp/cs/df/sim`, and builds the round4 binary from
  `../round4/sim.cpp` for the repro check.
- Runners (in `runs/`): `env.sh` (build, commands and the runner), `check_repro.sh` (repro check),
  `final.sh` (finals), `stress.sh` (stress), `peek2_r4.sh` and `df_probe1.sh` (for `DF_NOTES.md` sections 3 and 2).
- Results (in `runs/`): `repro.jsonl`, `final.jsonl`, `stress.jsonl`; `peek2_r4.jsonl` and `df_probe1.jsonl` belong to
  `DF_NOTES.md` sections 3 and 2.
- Tools: `summ.py`, with `runs/summ.sh` as its wrapper.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text.
  - Scripts not kept: swscan*.sh, s1-s3.sh, t2.sh (chain1-2.sh and t0-t1.sh were already missing).
  - Results not kept: swscan.jsonl, sweep1-4.jsonl, dev.jsonl.
  - Log not kept: final.log (a console copy of final.jsonl and stress.jsonl).

---

# Round 2

All new flags are opt-in. `check_repro.sh` still gives IDENTICAL on all 4 cases (284/257/244/199
fields). It was re-run after the last edit; the output is in `r2c4.log`.

Headline numbers are on fresh seeds 2024, 8675 and 5150. None of these was used for tuning or is on
the excluded list. Dev seeds were 3, 7 and 13.

Messages are counted as before: every message counts, including Alice's first (`df_msgs`). round4's
`rounds` = df_msgs - 1.

## Headline (fresh seeds; `r2final.jsonl`, `r2stress.jsonl`)

| case | config | KB (flattering) | x LB | msgs (mean) | message histogram | ok | honest KB / msgs / ok / retried |
|---|---|---|---|---|---|---|---|
| sym, fewest messages | `$SYMDF df_sfold=1` | **5.25** (5.24 / 5.26) | 2.60 | 5.50 | =4: 0, =5: 13, =6: 0, >=7: 3 (of 16) | 16/16, 0 silent | **5.86** / 7.6 / 16/16 / 0 |
| sym, + plane-0 rate | `$SYMDF df_sfold=1 sw_alpha0=1.14` | 5.32 (5.31 / 5.32 / 5.34) | 2.63 | 5.46 | =4: 0, =5: 19, =6: 1, >=7: 4 (of 24) | 24/24, 0 silent | 5.94 / 7.4 / 16/16 / 0 |
| asym, robust | `$ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_max_msgs=40` | **3.105** (3.13 / 3.08) | 1.53 | 9.44 | all >= 7 | **16/16**, 0 silent | **3.86** / 10.9 / 16/16 / **2 of 16** |
| hybrid (dev seeds 3, 7 only) | `$SYM hyb=2` | 5.09 (5.10 / 5.07) | 2.52 | 7.5 | all >= 7 | 12/12, 0 silent | not run |
| Round 1 sym DF (ref) | `$SYMDF` | 5.24 | 2.59 | 6.63 | | 16/16 | 6.05 / 9.56 |
| Round 1 asym DF (ref) | `$ASYMDF` | 3.13 | 1.54 | | | 5/16 | 6.55 / 17.6 / 11 retries |
| round4 sym (ref) | `$SYM` | 5.06 | 2.50 | 7.75 | | 16/16 | |

LB = 2.02-2.03 KB.

Stress gate (n=20000, dA=dB=200, 2 x 64 trials, seeds 11 and 12):
- sym sfold: 128/128, 0 silent.
- sym a0114: 127/128, 0 silent (1 detected).
- asym (dA=40, dB=400, same flags): 126/128, 0 silent (2 detected).

### Symmetric message frontier

Fresh seeds, `$SYMDF df_sfold=1`.

- **Exactly 4 messages: not reached** (0/40 runs over both sym configs).
  - Message 4 would have to be Bob's "zero" with no suspects. But Bob has about 22 suspects
    (pairs) on every run.
  - Pre-queries are the only way to clear them earlier, and they cost far too much (see below).
- **<= 5 messages: 13/16 runs (81%) at 5.25 KB.**
  - The 3/16 that need more take 7 messages.
  - The cause is one SW increment (a NACK + increment pair adds 2 messages), or one extra residual
    round when Alice misses an element in stage 2.
- **<= 6 messages:** 13/16 at 5.25 KB, or 20/24 (83%) at 5.32 KB with `sw_alpha0=1.14`.
- Target (a reliable <= 5 messages at <= 5.35 KB): **met on average (5.5 messages, 5.25 KB), but not
  reliably.** 19% of runs still take 7 messages.
- Higher SW rates did not remove the tail.
  - `sw_alpha0=1.14` (plane 0) and `sw_alpha=1.23` (plane 1, dev) each still leave about 1 run in 8
    with a stage-1 increment. Verbose seed 2024, trial 5: first = 27046 bits vs 26445, i.e. one +3%
    increment (verbose debug log, not kept).
  - Higher stage-2 rates (`df_sw_alpha=1.18`) change nothing.

Round 2 dev sweeps (files removed; dev seeds 7 / 13, 8 trials each, $SYMDF df_sfold=1): base 5.26 / 5.23 KB,
5.38 / 5.00 msgs; higher rates (sw_alpha0=1.12 sw_alpha=1.25 df_sw_alpha=df_sw_alpha2=1.2) 5.37 / 5.37 KB,
5.13 / 5.25 msgs; sw_alpha=1.23 5.28 / 5.26 KB, 5.38 / 5.00 msgs; sw_alpha0=1.14 5.32 / 5.31 KB, 5.13 / 5.00
msgs; df_sw_alpha=1.18 df_sw_alpha2=1.15 5.29 / 5.27 KB, 5.38 / 5.25 msgs. Asym with df_fresh=2 under the
14-message cap: r2=9 7/8 3.15 KB, 7/8 3.18 KB; r2=7 7/8 3.10 KB, 4/8 3.12 KB. (The sw_alpha0=1.14 and
df_sw_alpha=1.18 lines are also printed in the kept `r2c4.log`.)

## What was built (Round 2)

### `df_sfold=1` (lever c; the one that worked)

- Bob's stage-1 suspects ride on his first non-zero stage-2 residual message. Before, they went on
  a separate message after the zero.
- Bob predicts Alice's final commit footprint on M as M1_A - M (I_B \ X_bo). The prediction is exact
  once her leftovers are committed.
- The query hashes are matched against all of A, so the answers are exact even while Alice is still
  decoding.
- Alice's answers ride on her next message. Bob's final message is counted only if it has something
  to say.
- Dev: 6.6 -> 5.0-5.4 messages at the same bytes.

### `df_pq=2 df_pq_m=..` (lever b; negative)

Pre-queries of Bob's low-confidence commits.

- bt margins are uninformative: all of Bob's commits, true and false, have margin >= 20.
- BP LLR does separate them. All false commits are below 8 and most are below 3, but about 105 true
  commits are also below 3.
- Querying everything below 3 costs +0.78 KB of hashes (dev seed 1: 5.95 vs 5.17 KB; r2dev.jsonl, not kept) and still
  leaves 4.3 suspects.
- The swap-tie idea (each false commit has a near-tied miss) gives no usable predictor. False
  commits are self-covered, so a coverage test cannot separate them from true commits.

### `df_fresh=N df_rb df_kb` (goal 3 "fresh rows on a stall"; not useful)

- On a stall, Bob appends a new SW-coded row block: degree 3, 12 rows per stuck element + 32.
  Alice then decodes on the union of all stage-2 blocks.
- It works mechanically. But the stalls were not decoding stalls (see `df_max_msgs` below).
- Uncapped dev runs, r7 + fresh vs r7 alone (`hgf.jsonl`, lines hgf3_*, written by `r2c3.sh`):

  | | seed 7 | seed 13 |
  |---|---|---|
  | r7 + fresh | 8/8 at 3.14 | 7/8 at 3.16 |
  | r7 alone | 8/8 at 3.11 | 8/8 at 3.15 |

### `df_hgf=1 [hgf_depth=4 hgf_nodes=20000 hgf_maxu=32 hgf_llr]` (coordinator's hash-guided finish)

How it works:
- It triggers when the stage-2 residual has <= 32 non-zero rows.
- The decoding party runs a DFS:
  - pivot on the lowest non-zero row;
  - each flip must move that row toward 0;
  - candidates are ordered by BP evidence;
  - depth <= 4.
- It keeps the flip set whose intersection hash equals the other side's.
  - Bob checks against h(A \ x_A), which is already on every Alice message.
  - Alice checks against h(I_B \ x_B). Bob attaches it when his residual is small: 64 bits, plus a
    1-bit flag on every Bob message, charged.
- False accept <= list * 2^-64.

Result: correct but nearly idle.
- Dev: it fixes 0.12 runs per trial, with lists <= 1 and 29-6775 nodes.
- Asym finals: it fixes 0 runs (flattering) and 1-2 of 16 (honest).

Why it is idle:
- In asym, the stage-2 residual left after Bob's decode is entirely Alice's. In verbose runs Bob
  shows "true flips 0" every time (verbose debug log, not kept).
- Alice's 1-6 misses after her first stage-2 decode are fixed by plain BP after one residual from
  Bob ("changes 1").
- So there is nothing for a zero-communication finish to save.

### `df_max_msgs` (existing flag): the real asym fix

- Round 1's asym "stalls" were runs that hit the 14-message cap.
- Verbose seed 7, trial 0: Alice's first stage-2 decode happens at message 14 (verbose debug log, not kept).
- Stage-1 plus stage-2 SW increments take about 4 messages in asym (swmsg 3.75-4.25). The give-up
  rule then fired before stage 2 started.
- With the cap at 40, every dev and fresh run succeeds.
- With df_r2=7, M2 drops from 0.40 to 0.35 KB, for 3.08-3.15 KB in total.
- One dev run in 16 (seed 7, trial 6) needed 23 messages: a stage-2 false-commit cascade that
  converged.

### `hyb=1|2` (goal 2, the hybrid finish; function `run_hyb_tail`)

- Kept unchanged from round4: M1, Bob's first decode, r1 (with r1clip) and Alice's first decode.
- Then: a plain residual exchange on M.
  - Bob's suspects ride on his non-zero residuals, hashed over all of A.
  - Alice's answers ride on her next message.
  - At the end, an exact containment check covers anything not asked before.
  - Every message is counted.
- `hyb=2` adds round4's sa_float for Bob.

## Goal 2: why the hybrid cannot reach 4.85 KB

Numbers are from dev seeds 3 and 7 (`hyb.jsonl`).

| item | KB |
|---|---|
| target | 4.85 |
| fixed part: M1 2.76 + r1 1.55 + hash 0.016 | 4.33 |
| budget left for the whole tail | **0.52** |
| Alice's next residual (r2) | 0.37-0.39 |
| left after r2 | 0.13-0.15 |
| suspect hashes + answers (hyb=2, with sa_float) | 0.14-0.16 |

State after r1:
- Alice: 962-968 true commits, 52-61 false commits, **32-38 misses**.
- Bob (after his first decode, at the hook): **170-180 misses**, 50-58 false commits.
- r2 has to carry all of these errors. That is why it costs 0.37-0.39 KB on its own.

The pairs need at least about 20 suspect hashes of about 33 bits each, plus answers. That uses up
the rest of the budget before any later residual. In practice the later residuals cost 0.59-0.64 KB
over 3.3-3.7 messages.

Measured:

| config | KB (seed 3 / seed 7) | messages | notes |
|---|---|---|---|
| hyb=1 | 5.38 / 5.29 | 6.0 | 63-68 suspects without sa_float; ver 0.45-0.49 KB |
| hyb=2 | 5.10 / 5.07 | 7.5 | round4 itself to within noise (round4: 5.06 KB in 7.75) |

So Alice's misses are not the only blocker. Together the two sides still hold about 250 errors after
r1, and r2 plus the pairs cost about 0.5 KB before the tail starts. **The target is missed, so the
hybrid was not taken to fresh seeds.**

## Not done

- Goal 4 (symmetric kdist scan: weight 3 plus 5-15% of weight 8-16): not run, out of time.

## Caveats

- Flattering KB is the mean over successes, with oracle d.
- Honest numbers use the existing honest driver: PSE estimate, retries charged.
  - Honest asym retried 2/16 (1 per seed), and both retries succeeded.
  - Honest sym had 0 retries.
- Asym reaches 16/16 only because the message cap was lifted. It pays with about 9.4 messages:
  - SW increment rounds account for about 4 of them, residual messages for about 2.
  - Fewer asym messages would need stage-1 SW rates that never NACK. The asym `sw_alpha` (1.15) was
    not tuned this round.
- The hgf false-accept bound is never exercised in simulation, which compares exact 64-bit additive
  set hashes.
- Samples are small. The ">= 7 messages" fractions (3/16, 4/24) have wide error bars.

## Commands (WSL, from inside `runs/`; `source env.sh` and `build` first)

```
$BIN $SYMDF df_sfold=1 trials=8 threads=3 seed=S                                          # sym
$BIN $SYMDF df_sfold=1 $HSYM trials=8 threads=3 seed=S                                    # sym honest
$BIN $SYMDF df_sfold=1 sw_alpha0=1.14 trials=8 threads=3 seed=S
$BIN $ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_max_msgs=40 trials=8 threads=3 seed=S         # asym
$BIN $ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_max_msgs=40 $HASYM trials=8 threads=3 seed=S  # asym honest
$BIN $SYM hyb=2 trials=6 threads=3 seed=S                                                 # hybrid
```

Files of round 2:
- Code: `sim.cpp` (as in round 1).
- Runners (in `runs/`, all use `env.sh`):
  - `r2c3.sh`: asym r7, hybrid dev, sym finals, stress.
  - `r2c4.sh`: repro, asym finals, hyb=2, sym rates.
  - `r2c5.sh`: sym a0114 finals, stress.
- Results (in `runs/`): `hgf.jsonl`, `hyb.jsonl`, `r2final.jsonl`, `r2stress.jsonl`; log `r2c4.log`.
- Tools: `summ.py` (as in round 1).
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text.

Removed after review (2026-11-23): development sweeps and debug runs (sweep1-4, swscan, dev, r2dev, r2sweep1-3
and their scripts s1-s3, swscan*.sh, t2.sh, r2s1-2.sh, hgf1-2.sh, hgfdbg, nackdbg, hyb1.sh; all removed) and the
console copies final.log, hgf2.log (removed). Their outcomes are in the tables above. hgf.jsonl still holds the
hgf1/hgf2 dev lines with their options. (r2t1-3.sh and the logs r2c3.log and r2c5.log were already missing; not kept.)

## Files behind the numbers

- DF round 1: sym 5.24 KB, 2.59x in 6.63 messages, 16/16; asym 5/16; honest 6.05 KB; stress 127/128
  -> `runs/final.jsonl`, `runs/stress.jsonl` -> `runs/final.sh`, `runs/stress.sh` (with `runs/env.sh`, `sim.cpp`; print with `runs/summ.sh`).
- DF round 2: sym 5.25 KB, 2.60x in 5.50 messages, honest 5.86 KB; asym 3.105 KB 16/16, honest 3.86 KB;
  stress gates -> `runs/r2final.jsonl`, `runs/r2stress.jsonl` -> `runs/r2c3.sh`, `runs/r2c4.sh`, `runs/r2c5.sh`.
- `sim.cpp` with all flags off reproduces round4 (4 cases IDENTICAL) -> `runs/repro.jsonl`, `runs/r2c4.log`
  -> `runs/check_repro.sh`.
- Hybrid: hyb=1 5.38 / 5.29 KB, hyb=2 5.10 / 5.07 KB -> `runs/hyb.jsonl` -> `runs/r2c3.sh` (hyb=1),
  `runs/r2c4.sh` (hyb=2).
- Fresh blocks on a stall (3.14 / 3.16 vs 3.11 / 3.15 KB); message cap 40 -> `runs/hgf.jsonl` -> `runs/r2c3.sh`.
- Independent re-run on fresh seeds 9103/9104: sym 5.26 KB (2.60x) 15/16, honest 6.29 KB, asym 3.10 KB
  -> `../verify/verify5_df.jsonl` -> `../verify/verify5.sh` (uses `runs/env.sh`).
- Round 4 reference re-verified on fresh seeds: sym 5.06-5.09 KB, asym 3.19-3.20 KB -> `../verify/verify_df.jsonl`
  -> `../verify/verify_df.sh` (it builds the round4 binary from `../round4/sim.cpp`).
- `DF_NOTES.md` section 2 (one-shot decode table) -> `runs/df_probe1.jsonl` -> `runs/df_probe1.sh` (runs `df_probe.cpp`).
- `DF_NOTES.md` section 3 (round4 with bigger first messages, 5.00-5.93 KB) -> `runs/peek2_r4.jsonl`
  -> `runs/peek2_r4.sh`.
