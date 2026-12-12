# twoway/archive/backtrack: verify-and-backtrack decoder for bidirectional CommonSense

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

`sim.cpp` is a copy of `sc_study/bidir_sim.cpp` with opt-in additions. With the default
arguments it reproduces `bidir_sim` exactly: the baseline rows below match sc_study/REPORT.md §6
(11.35 / 11.19 / 13.11 KB, same seeds). Nothing outside this directory was modified.

## What changed

1. **`decoder=bt`: BP, then a search on the exact posterior.** Each party runs the existing BP. It
   then runs a local search on its own view `w = (own unique hits) - (other's undecoded hits)`. The
   exact objective is `sum_j log Poi(c_j(x) - w_j; mu_j) + sum_v x_v prior_v`, where `c_j` counts the
   candidates set to 1 in row `j`, and `c_j < w_j` is impossible because the other party only
   subtracts. The search starts from the BP hard decisions. Every flip or swap is a tentative guess
   that is kept only if the posterior improves; this is the backtracking step.

   An element is committed only if it is *verified*: reversing it, even with the best compensating
   swap, must cost more than `bt_margin` nats (`bt_mode=2`). Optional extras, none of which helped:
   a backtracking DFS for infeasible rows (never triggered), decimation with undo (`bt_decim`),
   annealing (`bt_sa`), and a greedy restart (`bt_restart`).
2. **`bp_float=1`: blocked candidates float.** A candidate blocked by the other party's
   fingerprints or diffs is no longer clamped to 0. It takes part in BP and in the search with prior
   `float_prior` but is never newly committed, so the other party's possible hallucination on it
   (+1s on its rows, a "ghost") is explained and not hallucinated around.
3. **`fp=diff`: fingerprints from the residual itself.** This is a protocol change with no new
   message. After the first residual, both sides know the residual they sent and the one they
   received, so the receiver sees the sender's changes `D`. Each of its candidates whose k rows all
   moved like a commit is blocked during avoidance. This is a free Bloom filter of the sender's
   commits. A *visibility guard* in the sender defers any new commit that a simultaneous un-commit
   hides on some row, so every commit the other party could mirror is recognisable. SMF
   fingerprints are still sent for the first residual, which Alice cannot diff because she never
   saw `y`.
4. **`avoid_rounds=2` with `resolving_round=-1`: per-element avoidance.** A blocked candidate may be
   committed, with the usual resolve pair, once the other party has decoded again since the hit.
   This gives the other party one chance to retract a hallucination first. Resolve pairs are
   allowed from the start, with the same pair cost (`log2 fs + fl` = 60 bits) and the same
   collision check as `bin/two_party.cpp` (in the CommonSense_SpatialCoupling folder, next to `limit_study/`).

Honesty: decoders use only the party's own set, the public matrix, the messages received, and
`d_own` as a prior, exactly as the baseline BP does. Ground truth is read only for `verbose>=2`
printing. Every bit sent is counted, and the existing message types keep the bidir_sim cost model.
The only new information flow is `D`, which both sides already hold.

## Reproduce

```bash
# in WSL, from inside runs/: the binary goes to /tmp/cs/backtrack/sim (WSL wipes /tmp when it
# idles; final1.sh always rebuilds it, and run.sh and final2.sh to final4.sh rebuild it when it is missing).
# The final scripts append to results.jsonl.
bash build.sh
bash final1.sh                     # baselines: mp 8.5, bp 7.0, bp 6.0
bash final2.sh 6.0 6.5 7.0; bash final2.sh 5.5 5.0   # new, symmetric
bash final3.sh dec_only 7.0 6.0    # ablations: dec_only | dec_only_nf | proto_bp | diff_bp_fl
bash final4.sh new 3.0 3.5 4.0 5.0 # asymmetric: base_mp | base_bp | new | dec_only
# headline config:
/tmp/cs/backtrack/sim n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 matrix=uniform ratio=5.5 \
   decoder=bt bt_mode=2 fp=diff bp_float=1 resolving_round=-1 avoid_rounds=2
```

Files. Code: `sim.cpp`. Runners: `runs/build.sh`, `runs/final1.sh` to `runs/final4.sh`, `runs/run.sh`
(`bash run.sh OUTFILE key=value ...` for single runs). Results: `runs/results.jsonl` (final rows,
seed 1) and `runs/explore.jsonl` (exploration rows from ad-hoc runs; their command lines are not
recorded, so no kept script regenerates them exactly). Tools: `summ.py` (one-line summary of a row, used by the final scripts).
Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text.

## Results (n = 100000, k = 5, uniform matrix, 8 trials, seed 1, cost with the best residual coder)

Symmetric |A\B| = |B\A| = 1000, LB = 2.02 KB, max_rounds = 10 for all rows:

| variant | ratio | ok | rounds | total KB | x LB | first | resid | finger | resolve |
|---|---|---|---|---|---|---|---|---|---|
| baseline MP | 8.5 | 8/8 | 7.00 | 11.35 | 5.62 | 5.15 | 3.93 | 2.13 | 0.14 |
| baseline BP | 7.0 | 8/8 | 7.00 | 11.19 | 5.54 | 4.35 | 4.23 | 2.19 | 0.42 |
| baseline BP | 6.0 | 8/8 | 8.12 | 13.11 | 6.48 | 3.85 | 6.64 | 2.36 | 0.25 |
| **new (bt + float + diff + avoid)** | 5.0 | 8/8 | 7.88 | 8.18 | 4.05 | 3.40 | 3.76 | 0.86 | 0.16 |
| **new** | **5.5** | 8/8 | 6.88 | **7.87** | **3.89** | 3.62 | 3.24 | 0.87 | 0.15 |
| **new** | 6.0 | 8/8 | 6.12 | 7.94 | 3.93 | 3.85 | 3.07 | 0.88 | 0.15 |
| new | 6.5 | 8/8 | 6.12 | 8.29 | 4.10 | 4.10 | 3.17 | 0.88 | 0.14 |
| new | 7.0 | 8/8 | 6.12 | 8.34 | 4.12 | 4.35 | 2.94 | 0.89 | 0.14 |
| ablation: decoder only (bt + float, original SMF protocol) | 5.5 | 8/8 | 7.00 | 8.67 | 4.29 | 3.62 | 2.85 | 2.08 | 0.13 |
| ablation: decoder only | 6.0 | 8/8 | 7.00 | 8.74 | 4.32 | 3.85 | 2.73 | 2.03 | 0.13 |
| ablation: decoder only | 7.0 | 8/8 | 7.00 | 9.12 | 4.51 | 4.35 | 2.64 | 1.99 | 0.13 |
| ablation: search without floating (original protocol) | 6.0 | 8/8 | 7.88 | 14.59 | 7.22 | 3.85 | 4.01 | 3.20 | 3.53 |
| ablation: old BP + diff + float | 7.0 | 8/8 | 7.00 | 9.11 | 4.51 | 4.35 | 4.00 | 0.65 | 0.11 |
| ablation: old BP + diff + float + avoid | 7.0 | 8/8 | 6.00 | 9.02 | 4.46 | 4.35 | 3.91 | 0.65 | 0.11 |

Asymmetric |A\B| = 200, |B\A| = 2000, LB = 2.03 KB (max_rounds 40 except MP, as in REPORT §6.4):

| variant | ratio | ok | rounds | total KB | x LB |
|---|---|---|---|---|---|
| baseline MP | 8.0 | 8/8 | 7.0 | 7.74 | 3.81 |
| baseline BP | 5.0 | 8/8 | 7.0 | 7.71 | 3.79 |
| new | 5.0 | 8/8 | 5.0 | 5.59 | 2.75 |
| new | 4.0 | 8/8 | 5.0 | 4.97 | 2.44 |
| new | 3.5 | 8/8 | 5.0 | 4.68 | 2.30 |
| **new** | **3.0** | 8/8 | 5.0 | **4.39** | **2.16** |
| new | 2.5 | 7/8 (1 failure, not silent) | 5.0 | 4.08 | 2.01 |
| decoder only (original protocol) | 3.0 | 8/8 | 7.0 | 4.63 | 2.28 |

There were 0 silent errors in every row, and in all of `explore.jsonl`.

**Summary.** Symmetric cost falls from 11.19 KB to **7.87 KB (-30%; 5.5x to 3.9x LB)**, with 6.9
rounds instead of 7. Asymmetric cost falls from 7.71 KB to **4.39 KB (-43%; 3.8x to 2.2x LB)**,
with 5 rounds instead of 7. About three quarters of the symmetric gain comes from the decoder
(search + floating): it alone reaches 8.67 KB. The rest comes from replacing fingerprints after
round 1 by diff blocking.
In the asymmetric case the decoder alone gives almost all of it.

## What worked, what did not (see explore.jsonl; mostly n=20000, dA=dB=200, 9-12 trials)

* **Margin-verified local search** is the key decoder change. In Bob's first round (ratio 6, full
  scale) it commits 858 true + 75 false elements. BP's LLR > 3 rule decoded about 65% of Bob's
  elements in round 1 (129/200 in the small-scale trace). 271 of
  those true positives had a *negative* BP LLR, so BP's fixed point is a poor decision rule here
  even though it is a good starting point.
* **Floating ghosts are essential.** The same search with blocked candidates clamped to 0 (the
  baseline behaviour) costs 14.59 KB. It invents elements to explain the other party's
  hallucinations, and those inventions are then mirrored and resolved.
* **Per-element avoidance** cut resolve-pair cost from 0.12 to 0.02 KB at small scale
  (0.74 to 0.16 KB at full scale), because hallucinations are retracted instead of mirrored.
* **A stronger MAP search hurts.** Annealing, a greedy restart, and BP-guided decimation with
  backtracking all find configurations with a *higher* posterior than the truth: in round 1 the
  greedy start has objective -13441 against -13877 for the truth. They also produce more false
  positives (greedy: 398 true + 516 false). Below the per-round information threshold the posterior
  is diffuse, so its mode is not the answer. The useful backtracking is local and stays near the
  BP fixed point. In one bad round (Alice, ratio 5) the search did end 470 nats *below* the truth,
  so there are search failures too, but annealing did not fix them.
* **Spatial coupling is still not rescued.** At full scale, 3 trials, symmetric: coupled 5% TLE +
  new decoder costs 8.63 KB at 6.0 (8.0 rounds) and 10.48 KB at 5.0 (13.3 rounds), against 7.94 and
  8.18 KB uniform. Asymmetric at 2.5 it succeeds 1/3 times. The wave-needs-alternations mechanism of
  REPORT §6.3 remains.
* **k = 4 and k = 6** were no better than k = 5 (small scale: 1.69-1.86 KB vs 1.70 KB).
* **Keeping the hiding un-commit** (`guard_mode=1`) instead of deferring the hidden commit is worse
  (1.84 vs 1.70 KB): kept hallucinations get mirrored.
* The exact two-way "full" rule (`w_j == #candidates`) never fires. `w` is independent of a party's
  own commits, so there are no exact zero decisions to build on. That is why the exact-rule /
  contradiction-driven backtracking suggested for one-way peeling has nothing to work with here.

## Caveats

* 8 trials per final row, and 3 for the coupled checks. Success-rate differences of 1/8 are noise,
  and so are cost differences of about 0.1-0.2 KB (for example 5.5 vs 6.0).
* `avg_total_best_KB` averages over successful trials only, as in bidir_sim.
* The baseline residual coder already credits "best of global / block / diff coding" per message
  (+2 bits), and the same is used here. The first message keeps the mod-q + BCH model, which is the
  largest remaining item (3.6 KB vs 2.7 KB ideal at 5.5).
* `fp=diff` relies on the sender's visibility guard, and its safety argument is the same as SMF +
  resolve pairs (60-bit pair, collision check). Its measured false-block rate is reported as
  `avg_diff_blocks`. Like SMF, it is protection against mirrored hallucinations, not a proof of
  correctness. An 8-byte set hash would make the result verifiable; it was not added here.
* Like the baseline, both parties know |A\B| and |B\A| (used as BP/search prior).
* `avg_deferred` counts commits postponed by the visibility guard, which grow at low ratio. They are free in bits but
  cost progress.
* While this ran, C: was 100% full for a while (writes failed; not caused by this work), and WSL
  restarted and wiped /tmp twice. The scripts rebuild the binary when it is missing.
