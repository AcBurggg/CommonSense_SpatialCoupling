# twoway/archive/protocol: a re-sized ping-pong for two-way SetX

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

Approach: change the **protocol** (what each message after the first contains, how big it is,
and how the end is checked), keep CommonSense's first message, matrix (uniform, k = 5) and cost
model. Code: `sim.cpp` (copy of `sc_study/bidir_sim.cpp`; the old ping-pong is still there, selected
by default, so baseline rows come from the same binary). New code path: `proto=fresh`
(`run_fresh`, `bp_generic`, `peel_exact`, `spec_rows`).

## Result (n = |A∩B| = 100,000, k = 5, 8 trials, seed = 1, same instances for every row)

Symmetric, |A\B| = |B\A| = 1000, LB = 2.02 KB:

| scheme | ratio l/|AΔB| | success | rounds | total KB | × LB | first | later msgs | fingerprints | resolve |
|---|---|---|---|---|---|---|---|---|---|
| CommonSense MP (baseline) | 8.5 | 8/8 | 7.00 | 11.35 | 5.62 | 5.15 | 3.93 | 2.13 | 0.14 |
| ping-pong BP (baseline) | 7.0 | 8/8 | 7.00 | 11.19 | 5.54 | 4.35 | 4.23 | 2.19 | 0.42 |
| ping-pong BP (baseline) | 8.0 | 8/8 | 7.00 | **10.87** | 5.38 | 4.88 | 3.44 | 2.12 | 0.43 |
| ping-pong BP (baseline) | 9.0 | 8/8 | 7.00 | 10.92 | 5.40 | 5.42 | 3.04 | 2.06 | 0.40 |
| **new (hybrid)** | 7.0 | 8/8 | 8.75 | 10.42 | 5.16 | 4.35 | 4.72 | 1.10 | 0.25 |
| **new (hybrid)** | 7.5 | 8/8 | 7.62 | 7.95 | 3.93 | 4.61 | 2.08 | 1.08 | 0.18 |
| **new (hybrid)** | **8.0** | 8/8 | **6.25** | **7.55** | **3.73** | 4.88 | 1.80 | 0.76 | 0.10 |
| **new (hybrid)** | 8.5 | 8/8 | 6.12 | 7.66 | 3.79 | 5.15 | 1.71 | 0.71 | 0.09 |
| new, all-fold (`msg_type=fold`) | 7.5 | 7/8 | 7.71 | 7.93 | 3.92 | 4.61 | 2.03 | 1.13 | 0.15 |
| new, all-fold | 8.0 | 8/8 | 6.25 | 7.55 | 3.73 | 4.88 | 1.80 | 0.76 | 0.10 |

Asymmetric, |A\B| = 200, |B\A| = 2000, LB = 2.03 KB:

| scheme | ratio | success | rounds | total KB | × LB | first | later | fingerprints | resolve |
|---|---|---|---|---|---|---|---|---|---|
| CommonSense MP (baseline) | 8.0 | 8/8 | 7.00 | 7.74 | 3.81 | 5.26 | 1.07 | 1.20 | 0.21 |
| ping-pong BP (baseline) | 5.0 | 8/8 | 7.00 | **7.71** | 3.79 | 3.60 | 1.60 | 1.48 | 1.03 |
| ping-pong BP (baseline) | 6.0 | 8/8 | 7.00 | 8.14 | 4.00 | 4.10 | 1.62 | 1.45 | 0.96 |
| **new** | **5.0** | 8/8 | **5.25** | **4.30** | **2.11** | 3.60 | 0.38 | 0.27 | 0.05 |
| **new** | 5.5 | 8/8 | 5.25 | 4.54 | 2.23 | 3.84 | 0.38 | 0.27 | 0.04 |
| **new** | 6.0 | 8/8 | 5.62 | 4.87 | 2.39 | 4.10 | 0.37 | 0.32 | 0.06 |

(asymmetric "new" rows: 5.0 and 6.0 were run with both `msg_type=fold` and `msg_type=hybrid`;
identical results, since Bob's misses stay below the 15 % threshold.)

0 silent errors in every row. **Symmetric: 10.87 → 7.55 KB (-30.5 % vs the best baseline on the
same seeds, -32 % vs the 11.06 KB target), 6.25 rounds instead of 7. Asymmetric: 7.71 → 4.30 KB
(-44 %), 5.25 rounds.** The first message is byte-for-byte the baseline's (same ratio, same
coder); all of the gain is in what follows it.

## What changed (protocol)

Message 1 is unchanged: Alice's CommonSense sketch of her whole set (mod-q + BCH coder). The party
with the smaller difference sends it (dA, dB are assumed known, as the baseline already assumes
for l and BCH tuning), so the first decoder has the most to decode and the least noise.

After that each party keeps a *believed intersection* I = own set \ own committed uniques, and
every message describes the sender's I against the receiver's I. Four changes:

1. **Every later message is re-sized** to the number of differences that are still expected
   (`l = ratio · u · f(n/u) + 32`, `u` from public counts: the receiver's remaining uniques
   `d - |X|`, plus `fold_noise`/`rest_noise` rows per expected noise element). The baseline
   re-sends the full l-row residual every round; once few differences remain, that costs about
   log(l/u) bits per remaining element per round. Two message types:
   * **fold** (`msg_type=fold`): the sender folds its residual onto fewer rows with a public
     balanced random row map (row j → row π(j) mod l'). The sender knows this vector exactly, so
     it is coded with CommonSense's own residual coder (rANS under a fitted Skellam / block
     variant, best of, +2 bits), with no Slepian–Wolf overhead. The receiver's view of a fold is
     exactly the fold of the shared residual (checked: 0 mismatching rows, `verbose=3`).
   * **fresh** (`msg_type=fresh`): a new sketch of the sender's I on a new public matrix (any
     size, uniform or coupled), coded like a first message (mod-q + BCH for the Skellam
     difference, ~1.5× entropy).
   * `msg_type=hybrid` (final): fold, except for a heavy-noise step (sender's misses > 15 % of
     the receiver's expected work) and after a stalled decode, which get a fresh sketch (see 3).
2. **The decoder keeps soft information and can undo.** Each party's BP (same row DP, damping and
   stopping rule as `BPParty`) uses the extrinsic LLRs accumulated over all earlier messages as
   its prior, and its own earlier commits are signed variables (-1: "that commit was a false
   positive"), so a later message can un-commit them. Commit rule: all flips with LLR > 0 if
   that zeroes the residual, otherwise only LLR > tau (1 for noisy steps, 6 for one-way steps
   that did not finish, so a stalled one-way decode does not poison later rounds).
3. **Flow control.** A one-way step (sender believes it has no misses) uses the noise-free model.
   If a decode stalls (one-way decode left a residual, or nothing flipped), the next message is
   fresh, because a fold keeps the old geometry and therefore the stopping set that stalled it.
   If the receiver is the only one with misses, it sends a 64-bit request instead of a sketch
   the other side could not use, and gets a fresh one-way sketch back.
4. **End-of-protocol hallucination check instead of SMF fingerprints every round.** A common
   element decoded as unique by *both* parties keeps every linear sketch consistent (it cancels
   in M(1_B - 1_A) - M(x̂_B - x̂_A)), so no sketch or set hash can see it; only a disjointness test
   of the two committed sets can. The final decode (zero residual) triggers a 3-step test:
   V1 = bit vector of h1 over one party's commits (attached to the last one-way message,
   `fp_mode=3`), V2 = bit vector of h2 over the other party's survivors, then long (bin, 34-bit)
   pairs for the few double survivors and a 1-bit-per-pair answer; true collisions are reverted
   on both sides. Bin counts are chosen from the public counts to minimise expected bits; the
   long hash keeps the per-pair false-match rate at failure_rate/|B\A| as in `bin/two_party.cpp`
   (in the CommonSense_SpatialCoupling folder, next to `limit_study/`).
   It catches Bob's false positives that Alice mirrored (4-14 per symmetric run at tau = 1).
   This check costs 0.86 KB instead of the baseline's 2.1-2.6 KB of fingerprints + resolve.

Typical symmetric run (ratio 8, fold): msg 1 (Alice→Bob, 16000 rows, 4.88 KB): Bob commits
~90 % of B\A (7-14 false positives, 70-120 misses) → msg 2 (fold to ~7200 rows, ~1.5 KB, rANS):
Alice decodes all of A\B plus Bob's false positives (mirrors) with Bob's misses as noise → msg 3
(fold to ~1100 rows, one-way, + V1): Bob decodes his misses → 3 short check messages. 6 messages.

## Cost accounting (what is counted)

* first message: identical to the baseline (`first_message_bits_per_counter` at the true dA, dB).
* fold messages: the residual coders of the baseline (global Skellam rANS, block-adaptive with 3
  block sizes; best + 2 bits) + 64 header bits (|I_s|, |X_s|, new size, flags).
* fresh sketches: `l · first_message_bits_per_counter(mu_r, mu_s)` with mu from
  max(sender's estimate, true count) of each side's remaining elements + 64 header bits. Using the
  true count when it is larger is the same assumption the baseline makes for message 1 (a coder
  tuned to the true load); with the estimate alone the BCH tuning could be too optimistic.
* request: 64 bits. Check: bit vectors rANS-coded like the baseline's fingerprints (+32), pairs
  at (log2 bins + long-hash) bits, 8 bits per message for counts/flags, 1 bit per pair answer.
* rounds = every message sent, including the request, the check messages and the final
  answer. The baseline's `rounds` counts decode passes and does not count a final ack, so this is
  the stricter count.

## Honesty

Decoders see only: own set, public hash functions/matrices/fold maps, received messages, and the
counts in received headers. The simulator builds each receiver's view as M(own I) - M(sender's I),
which is exactly own sketch minus received sketch (verified against the folded residual).
Ground truth is used only to (a) score success / silent errors, (b) print traces, (c) set the
fresh-sketch coder load to max(estimate, truth) as described above (cost only, never decoding).

## Negative results (4 trials unless noted; rows in results.jsonl)

| variant | case | success | rounds | KB | why |
|---|---|---|---|---|---|
| coupled first message (sc 10 %, TLE, BP 2000 it), rest as final | sym r=8 | 3/4 | 11.7 | 11.68 | one-shot noisy BP gains nothing from coupling: Bob decodes the same ~85-90 % (also at n=20000: 1.88 vs 1.82 KB); the coupled bulk is more loaded, so the misses are harder later |
| coupled fresh one-way sketches (k=8, 5×u, `msg_type=auto`) | asym r=6 | 4/4 | 6.0 | 5.04 vs 4.87 | at u = 200, n/u = 500 the coupled chain is short and the finite-size gap dominates; it stalled (67/200 decoded) and needed a second sketch |
| coupled fresh noisy steps (`rest_matrix=sc`; development run, older defaults, seen only as printed output; no result file is kept for it, and results_dev.jsonl is not kept) | sym r=8 | 3/3 | 8.0 | 10.66 vs 8.4 uniform | the other party's misses are -1 noise with the same spatial profile: the coupling argument of REPORT §6.3 applies unchanged |
| SMF fingerprints with every sketch (`fp_mode=0`) | sym r=8 | 4/4 | 5.25 | 8.71 | both parties fingerprint; 1.8 KB vs 0.86 KB for the 3-step end check |
| 2-message end check (`fp_mode=1`) | sym r=8 | 8/8 | 6.25 | 7.82 | one round fewer than fp_mode=2, 0.27 KB more than fp_mode=3 |
| fresh noisy steps (`msg_type=auto_fold`) | sym r=8 | 8/8 | 6.12 | 8.01 | Slepian-Wolf coder ~1.5× entropy vs rANS for a fold |
| all-fold, fold_ratio 6.5 | sym r=8 | 2/4 | 7.0 | 7.75 | folds below ~8 rows/element stall: the fold inherits the previous geometry's cancellations |
| all-fold (no hybrid rule) | sym r=7 | 0/4 | - | - | Bob's misses (~20 %) make the folded noisy step stall; hybrid sends a fresh sketch there: 8/8, 10.42 KB |
| first message below Bob's partial-decoding threshold | asym r=4.5 | 0/4 | - | - | Bob's BP decodes almost nothing; the later re-sized messages assume most of the work is done |
| tau = -1 (commit when P(unique) > 0.27; development run, auto_fold; not in results.jsonl, no result file is kept for it) | sym r=8, 3 trials | 0/3 | - | - | too many mirrored false positives; noisy steps stop converging |
| full-duplex first round | (analysis) | | | | a first message carries I(y;x_own)/coder ≈ 0.26 useful bits per bit at the best load (`proto=calc`), the least efficient message type; sending two of them doubles that cost |
| multi-seed coupling | not run | | | | the coupled first message already decodes no more than the uniform one; more seeds cannot help a step whose limit is BP's noisy threshold, not the wave |

## Where the remaining bytes are, and limits

At the final point (7.55 KB = 3.73 × LB) the first message is 4.88 KB (65 %). With the existing
coder a first message gives the receiver at most I(y; x_B)/coder-bits ≈ 0.26 bits per bit
(`/tmp/cs/protocol/sim proto=calc`: mu = 0.3-0.4, symmetric), so even a MAP decoder needs ≥ LB_B/0.26 ≈ 3.9 KB
for message 1 if Bob is to decode everything from it; BP gets ~0.19. Better first-message
decoding (the decoder/backtracking directions) and a better Slepian–Wolf coder for message 1
are what is left; this protocol passes any such gain through, because later messages are
sized to what is actually left.

## Caveats

* 8 trials per final row (4 for negative rows). Success has a cliff in the first-message ratio:
  hybrid is 8/8 at 7.0-8.5 but rounds rise to 8.75 at 7.0; all-fold failed at 7.0 (0/4) and
  7.5 (7/8). Asymmetric fails at 4.5 (0/4). Pick the ratio with margin (8.0 sym, 5.0-5.5 asym).
* 8 trials cannot certify the 1e-7 failure rate the SMF targets; the check's long hash is sized
  for it (34 bits), but its correctness assumes the mirrored-hallucination model above.
* Sizes use dA, dB as known (as the baseline does for l and BCH tuning).
* In results.jsonl the `decoder` field is meaningless for `proto=fresh` rows (always BP inside
  `run_fresh`); the `avg_residual_*` fields hold all later messages (folds, fresh sketches,
  headers, requests); `avg_finger_KB` the check's bit vectors; `avg_resolve_KB` its pairs/acks.
* Not run at paper scale (|A∩B| = 1M): ~10 s per trial here, so feasible, but not done.
* tau, fold_ratio, rest_ratio were tuned on these instances (seed = 1, 3-4 trials) before the
  final 8-trial runs on the same seed; an independent seed would be a fairer test.

## Reproduce

```bash
# WSL, from inside runs/
bash build.sh                                                    # -> /tmp/cs/protocol/sim
NEW="proto=fresh fp_mode=3 msg_type=hybrid fold_ratio=8 fold_ow_ratio=7 tau=1 rest_ratio=6.5"
/tmp/cs/protocol/sim n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 seed=1 matrix=uniform ratio=8 $NEW
/tmp/cs/protocol/sim n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 seed=1 matrix=uniform ratio=5 $NEW
/tmp/cs/protocol/sim n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 seed=1 matrix=uniform ratio=8 decoder=bp   # baseline
# add verbose=2 trials=1 threads=1 for per-message traces; proto=calc for the information table
bash final.sh all                                                # final.sh rows (msg_type=fold) -> results.jsonl
python3 ../summ.py results.jsonl
```

Files. Code: `sim.cpp`. Runners: `runs/build.sh`, `runs/run.sh` (used by `final.sh`; it builds
nothing), `runs/final.sh` (`sym`, `asym`, `neg`, `hybrid` or `all`). Results: `runs/results.jsonl`
(final rows). Tools: `summ.py` (row summary, from a file or from standard input).
Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text.
Not kept: `trace.sh` (a per-message trace printer, verbose=2; the typical run is described above).
Not kept: `results_dev.jsonl` (earlier development rows with older defaults; not comparable).
