# jointdec: a two-way decoder that models the other party explicitly

*Layout (2026-11-23): code and notes are in this folder, result files in `runs/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

`sim.cpp` is a copy of `sc_study/bidir_sim.cpp` with opt-in additions. With default flags it is
the original simulator (same decoders, same protocol, same cost model, same seeds). The rows marked
"baseline" below come from this binary with default flags.

## The idea in one paragraph

Bob decoded Alice's sketch, so he knows `y = M1_B - M1_A`. He also knows his own commitments and
the shared residual `r = y - M x_B_hat + M x_A_hat`. So he knows **the exact per-row counts of
Alice's committed columns**, `S_A = r - y + M x_B_hat >= 0`, at every round, for free. That is
an explicit, exact model of what the other party has done. It is enough to replace CommonSense's
entire SMF machinery (fingerprints, AVOID-phase blocking, collision-resolving pairs). A
hallucination pair (a common element committed by both parties, invisible in the residual
because it cancels) always has all k of its rows covered by `S_A`. So a containment test over
Bob's committed elements never misses a pair. Coincidental coverage happens with probability
about `(1 - e^{-k c_A / l})^k` per element (0.2% to 2%), and costs one hash. In the baseline the
SMF costs 2.3–2.8 KB of the ~11.3 KB, and its AVOID-phase blocking holds back about 2% of true
elements until the resolving stage. That forces about 2 extra rounds even though both BP
decoders have converged by round 4.

## What changed (all opt-in, default = original)

* `smf=0`: no fingerprints, no blocking, no collision pairs (finger_s = 1).
* `verify=2` (default when `smf=0`): **incremental containment verification**.
  * At each of his turns, after decoding, Bob takes every committed element that is covered by
    `S_A` and not yet queried. He sends a b-bit hash of each, piggybacked on his residual
    message. The bits are Elias-gamma count + `ns * b`, with
    `b = ceil(log2(ns * |A| / failure_rate))`, about 43–46 bits.
  * At the start of her next turn, Alice answers each query with 1 bit on her next message: is
    the element in her set A?
    * Yes: it is common. Both copies are reverted and blocked forever. Alice applies Bob's revert
      to the residual she sends herself: she knows the column because the element is in A, and
      Bob's revert is implied by the answer bit. So the shared residual never shows a
      half-removed pair (this simultaneity was needed; see "what failed").
    * No: the element is certified as B\A, and Bob clamps it.
  * At the end, Bob checks only the newly covered elements. That costs one extra message if
    Alice decoded last, plus Alice's answer if there were suspects. All rounds are counted.
* `verify=1`: the same test done only once, at the end (complete, but always 1–2 extra rounds).
* `decoder=jd`: the BP party decoder with these changes:
  * exact noise mass instead of the moment fit: `T = k*d_own - sum_j w_j` is the other party's
    still-undecoded column mass (from public counts), spread by the public row profile;
  * an active-set schedule, so rows whose variables did not move are skipped (same results,
    about 1.5x faster);
  * a separate commit threshold for each party's first decode (`commit_first`). A wrong
    commitment is now cheap (it becomes a pair that costs ~45 bits to clear), while a correct
    first-turn commitment saves ~10–18 bits of later residual diffs per element;
  * optional BP-guided decimation with backtracking (`decim=...`, see negative results).

Everything a decoder uses is its own set, the public matrix and counts (`|A|`, `|B|`, and
`dA`, `dB`, which the original simulator already treats as known), `y` (Bob only), and received
messages. Ground truth is used only for the success check and for diagnostic counters
(`avg_pairs_true`, `dump_rounds` lines).

## Reproduce

```bash
# WSL / Linux, from inside runs/. There are no run scripts: the rows of results.jsonl were written
# by commands like these; no script records the exact command of each row.
mkdir -p /tmp/cs/jointdec && g++ -O3 -march=native -std=c++17 -o /tmp/cs/jointdec/sim ../sim.cpp -lpthread
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3"
/tmp/cs/jointdec/sim $S ratio=7.0 decoder=bp                                   # baseline BP
/tmp/cs/jointdec/sim $S ratio=7.0 decoder=jd smf=0 verify=2 commit_first=0.5   # new
/tmp/cs/jointdec/sim n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 ratio=5.0 decoder=jd smf=0 verify=2 commit_first=0.5
# per-round trace: add dump_rounds=1 verbose=1
python3 ../summarize.py    # table from results.jsonl
```

Files. Code: `sim.cpp`. Runners: none (commands above; `../combined/runs/build.sh` also builds this
binary). Results: `runs/results.jsonl` (the rows of the tables below) and
`runs/explore_asym_sc_r4.5_1trial.jsonl` (the 1-trial coupled asymmetric run). Tools: `summarize.py`.
Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text.

## Results (trials = 8 unless noted, seed = 1, so every row at a given (n, d, ratio) uses the same instances)

All costs use the original cost model: first message = mod-q + BCH; residuals = best of
Skellam-rANS / block / residual-diff coders (+2 bits); fingerprints = rANS bit vectors; resolve =
pairs. The new protocol adds one row, `verify` = Bob's suspect hashes + Elias-gamma counts +
Alice's answer bits. `total` = sum of all of these, averaged over successful trials, as in the
original. LB = 2.02 KB (symmetric), 2.03 KB (asymmetric). Raw lines: `results.jsonl`.

### Symmetric, |A ∩ B| = 100K, |A \ B| = |B \ A| = 1000, k = 5, uniform matrix

| scheme | ratio | ok | silent | rounds | total KB | × LB | first | residual | finger | resolve | verify |
|---|---|---|---|---|---|---|---|---|---|---|---|
| baseline MP (CommonSense) | 8.5 | 8/8 | 0 | 7.00 | 11.35 | 5.62 | 5.15 | 3.93 | 2.13 | 0.14 | – |
| baseline BP | 7.0 | 8/8 | 0 | 7.00 | 11.19 | 5.54 | 4.35 | 4.23 | 2.19 | 0.42 | – |
| baseline BP | 6.0 | 8/8 | 0 | 8.12 | 13.11 | 6.48 | 3.85 | 6.64 | 2.36 | 0.25 | – |
| **new: jd + smf=0 + verify=2, cf=0.5** | 5.5 | 0/6 | 0 | – | fail (stalls ~60% after 10 rounds) | | | | | | |
| new | 6.0 | 8/8 | 0 | 6.25 | 8.54 | 4.22 | 3.85 | 4.46 | 0 | 0 | 0.23 |
| new | 6.5 | 8/8 | 0 | 5.75 | 7.67 | 3.79 | 4.10 | 3.26 | 0 | 0 | 0.31 |
| new | 7.0 | 8/8 | 0 | 5.00 | **7.40** | **3.66** | 4.35 | 2.80 | 0 | 0 | 0.25 |
| new | 7.5 | 8/8 | 0 | 4.62 | **7.39** | **3.66** | 4.61 | 2.58 | 0 | 0 | 0.20 |
| new | 8.5 | 8/8 | 0 | 4.00 | 7.69 | 3.80 | 5.15 | 2.39 | 0 | 0 | 0.16 |

Threshold (lowest ratio with 8/8 within the original 10-round cap): new 6.0, baseline BP 6.0
(report), baseline MP 8.0–8.5. The threshold does not move. What moves is cost and rounds at
every ratio: −34% bytes at the best operating point (7.39 vs 11.19 KB) with 4.6–5.0 rounds
instead of 7, and −35% at the shared threshold (8.54 vs 13.11 KB at 6.0).

### Ablations (symmetric, ratio 7.0 unless noted; same seeds)

| variant | rounds | total KB | note |
|---|---|---|---|
| baseline BP (SMF) | 7.00 | 11.19 | |
| jd decoder, SMF kept (exact noise, active set) | 7.00 | 11.04 | decoder change alone: −1.3% |
| BP decoder, smf=0 + verify=2 | 5.38 | 7.97 | **protocol/verification change alone: −29%** |
| jd, smf=0 + verify=2, cf=3 (default) | 5.50 | 7.99 | exact noise ≈ fitted noise |
| jd, smf=0 + verify=2, cf=0.5, noise=fit | 5.25 | 7.46 | first-turn threshold is what helps |
| jd, smf=0 + verify=2, cf=0.5 (exact) | 5.00 | 7.40 | |
| jd, smf=0 + verify=1 (end-only check), cf=0.5 | 5.75 | 7.37 | same bytes, +0.75 rounds |
| jd + decimation with backtracking, cf=0.5 | 5.00 | 7.51 | negative (see below) |
| MP decoder, smf=0 + verify=1, ratio 8.5 | 6.00 | 8.72 | vs 11.35 with SMF: the check also helps the paper's decoder |

### Asymmetric, |A \ B| = 200, |B \ A| = 2000

| scheme | ratio | ok | rounds | total KB | × LB | first | residual | finger | resolve | verify |
|---|---|---|---|---|---|---|---|---|---|---|
| baseline MP | 8.0 | 8/8 | 7.00 | 7.74 | 3.81 | 5.26 | 1.07 | 1.20 | 0.21 | – |
| baseline BP (max_rounds 40) | 5.0 | 8/8 | 7.00 | 7.71 | 3.79 | 3.60 | 1.60 | 1.48 | 1.03 | – |
| new | 4.5 | 0/8 | – | fail (Bob's round-1 BP stalls at ~7% decoded) | | | | | | |
| **new** | 5.0 | 8/8 | **3.12** | **4.25** | **2.09** | 3.60 | 0.65 | 0 | 0 | 0.003 |
| new | 5.5 | 8/8 | 3.25 | 4.50 | 2.21 | 3.84 | 0.65 | 0 | 0 | 0.002 |
| new | 6.0 | 8/8 | 3.00 | 4.78 | 2.35 | 4.10 | 0.67 | 0 | 0 | 0 |

Asymmetric: **−45%** (4.25 vs 7.71 KB), 3.1 rounds instead of 7, same threshold (5.0).

### Coupled matrices (W = 5% of l, TLE), max_rounds 40

| scheme | case | ratio | ok | rounds | total KB |
|---|---|---|---|---|---|
| baseline BP | sym | 7.0 | 8/8 | 7.38 | 11.71 |
| new | sym | 6.5 | 8/8 | 7.50 | 8.46 |
| new | sym | 7.0 | 8/8 | 5.38 | 7.68 |
| new | sym | 7.5 | 8/8 | 5.00 | 7.63 |
| baseline BP | asym | 5.0 | 8/8 | 8.25 | 8.28 |
| new | asym | 5.0 | 8/8 | 3.50 | 4.44 |
| new | asym | 4.5 | 1/1 (exploratory, `explore_asym_sc_r4.5_1trial.jsonl`; the 8-trial run exceeded the 9-minute cap) | 13 | 8.81 |

The new protocol helps coupled matrices as much as uniform ones (11.71 → 7.68 KB), but coupled is
still 3–5% worse than uniform at equal ratio and gives no threshold gain.

## Why it works, and what limits it now

* SMF was the dominant overhead, through bytes (2.3–2.8 KB) and through rounds: AVOID-phase
  blocking makes the ~2% of true elements whose fingerprint collides wait for the resolving
  stage. With the S_A containment check, verification costs 0.002–0.3 KB.
* Once pairs are cheap to clear, a lower commit threshold in each party's first decode pays: the
  first-turn decisions are nearly free (they shrink r1), while later decisions cost ~10–18 bits each
  in residual diffs.
* The remaining cost at the best point (7.4 KB) is first message 4.35–4.61 KB (ideal 3.1–3.3) +
  residuals 2.6–2.8 KB. About 2.2 KB of that is r1 alone. Its entropy is bounded below by
  l·H(Poisson(k d_A / l)) ≈ 1.9 KB, because it essentially carries M·x_A uncompressed. These
  are coder/protocol costs, not decoder costs.

## Negative results (with numbers)

* **Exact noise model** (known other-party mass T, spread by the public row profile) vs the
  moment fit: 7.99 vs 7.97 KB at cf=3; 7.40 vs 7.46 at cf=0.5. For random columns the per-row
  Poisson is already the exact marginal, and BP's per-row Skellam/Poisson-binomial DP already uses
  sign and magnitude (a negative counter is handled exactly by the DP). So "mirror of the zero
  rule" adds nothing that BP was not already doing.
* **Decoder change with SMF kept**: 11.04 vs 11.19 KB. The decoder converges by round ~4 either
  way; SMF's blocking sets the round count.
* **Very aggressive commitment** (commit at LLR > 0 every round) diverges at ratio 5: false
  commitments explain the other side's noise and cascade (Alice 928 false, Bob 841 false after 10
  rounds). At ratio 7, cf=0 lowers residuals (2.59 KB) but the ~49 extra pairs cost 0.47 KB of
  verification (7.41 KB total, no gain over cf=0.5).
* **BP-guided decimation with backtracking** (the professor's hint, applied inside a party's
  decode): clamp the top 2% candidates by LLR, re-run BP, unclamp any whose own evidence turns
  negative.
  * At ratio 7 it lifts Bob's round 1 from ~70% to 82% decoded and finishes in 4–5 rounds, but
    total bytes are 7.51 vs 7.40: the extra wrong clamps become pairs to verify.
  * Below the BP threshold (sym 5.5–6.0, asym 4.0–4.5) the marginals carry too little
    information. Clamping overfits the noise: 326 of 945 clamps are false at ratio 6 with
    decim_llr=0. The false clamps support each other, so backtracking rarely fires, and it turned
    a successful ratio-6 configuration into a failure.
  * The useful kind of backtracking is the one this protocol already has: re-deciding
    commitments every round with hysteresis, and joint revert-and-block of verified pairs.
* **Coupling**: even with SMF gone, Bob's round-1 decode at ratio 7 is ~66% with the coupled
  matrix, the same as uniform. The decoding wave does not cross the bulk inside a single party's
  noisy decode (each party is near or below its single-party MAP limit; Bob's counting bound alone
  is ratio ≈ 6.0 symmetric). Asymmetric 4.5 coupled works only with 13 rounds (8.81 KB).
* **Full duplex**: not run, because it is degenerate for this protocol. A party's decoder input
  changes only when it receives the other party's update, and each decode runs to convergence. So
  in a simultaneous schedule every other message of each party would be an empty update: the same
  bytes, and no fewer sequential dependencies. Making both sketches available to both parties up
  front (both send a first message) would double the largest message (~4.4 KB more).
* **Incremental verification bug found and fixed**: if Alice reverts her copy of a confirmed pair
  before Bob reverts his, Bob's wrong commitment sits unexplained in her decode. She explains it
  with new false commitments, Bob absorbs those, and so on (coupled ratio 7: false commitments grew
  to 129 per side over 21 rounds). Applying both reverts in the same message fixes it.

## Caveats a skeptic should check

* Bob's use of `y`: he holds `y = M1_B - M1_A` after decoding the first message, which the
  original protocol also gives him. `S_A` is computed from `y`, Bob's own commitments and the
  shared residual only (`sim.cpp`, `bob_send_suspects`). Alice never uses `y`.
* Alice applies Bob's revert for a matched suspect on her side. That is legitimate: she knows the
  column (the element is in A), and the answer bit tells Bob to do the same. No extra information
  flows.
* Hash length: `b = ceil(log2(ns · |A| / 1e-7))`, about 43–46 bits, compared against all of
  Alice's set. That makes the 1e-7 failure target per query batch, the same `failure_rate` the
  SMF uses. A collision would wrongly block a true element (a detectable failure, not silent).
  None occurred.
* Rounds: verification messages are counted. That is +1 when Alice decoded last, +1 more if the
  final check had suspects, and +1 if Bob's last piggybacked suspects needed an answer. The
  original convention of not counting the final zero-residual message is kept.
* `d_A` and `d_B` are treated as known, exactly as the original simulator does (priors, SMF sizing,
  MP peel cap). jd uses them for the exact noise mass.
* 8 trials per point. The threshold statements (5.5 fails, 6.0 succeeds) rest on 6 + 8 trials,
  plus 3-trial exploration runs. `avg_pairs_true` counts pairs still present when the final check
  starts (most are caught earlier by the incremental queries), not all pairs ever formed.
* The residual coders are unchanged. Conditioning the residual-diff coder on the receiver's
  previous residual (both sides hold it) is an obvious further saving, but it is a cost-model
  change for an existing message type and was deliberately not used here.
* The run times (`avg_secs`) were measured on a shared machine and are only indicative.
