# CF protocol, honest version (`cf2.cpp`)

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`; the shared fresh-seed re-run script is in `../verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`; development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

The prototype `cfsim.cpp` (not kept since 2026-11-23) was left untouched. `cf2.cpp` is a copy (~1600 lines) with every modelled piece replaced
by a real message, and with an event-loop message schedule. LB = log2 C(|A|,|A\B|) + log2 C(|B|,|B\A|).

## What was built

- **Real coarse Slepian-Wolf message.** Alice's (S's) bucket counts mod 8 are sent as bit-plane syndromes of
  sparse parity matrices: plane 0 (parity), plane 1, and plane 2 (sent for dense or small levels, or when its
  model entropy is ≥ 6 bits). The receiver decodes each plane by BP with priors P(δ | c_R, lower planes).
  - Priors: u_R ~ Bin(c_R, q_R), u_S ~ Poisson. After plane 0 they are refit from the exact D = U_R − U_S
    (the |U_S| per group is in the header) and from the number of odd buckets.
  - Matrices: zigzag degree-2 columns (no degree-2 cycles), plus de-duplication of light columns (no weight-2
    codewords).
  - Column-weight mixes come from density evolution with mixture channels (`de_cf.py`, which imports
    `oneway/irr/de_lp.py` read-only). Plane 0 at level 0 uses M0 (DE threshold 1.106x the entropy; regular
    k=3 gives 1.238). Sparse later levels use the IRR mix.
  - Decoder fallbacks after a BP failure:
    - MITM minimum-cost search up to weight 4 (full sorted pair table, with combination-count safety limits).
    - OSD with order-2 reprocessing (nr ≤ 2048), only when there is enough redundancy, with an adaptive
      margin. Solutions with free variables are rejected.
  - Verification: a 32-bit coarse hash, emulated as equality with the truth. On a mismatch the receiver sends
    a NACK, then a top-up. Top-up k adds `ctop·2^(k-1)` of the plane's rows (25% for planes under 400 rows).
    The protocol aborts after `ctop_max=5` top-ups.
  - Ambiguous buckets (posterior < 1 − 1e-3) or |δ| > 3 are marked X and pushed to the next level's dense
    pool.
  - Every bit is charged: rows, plane headers, group headers, NACK headers.
- **Small-plane row floor (new this round).** When the expected odd count k < 64, plane 0 gets at least
  `1.8·k_hi·log2(e·l/k_hi)+20` rows and plane 1 at least `k_hi+16`, with k_hi = k + 3√k + 3. Without it,
  level-2 planes (≈1.2 expected uniques, 4–6 actual) failed BP, MITM and OSD, causing 4/48 coarse aborts on
  tuning seed 301. This floor fixed it.
- **Sign message.** An adaptive KT code per group over {0, +1, −1, −2, −3, X}. It also carries a 16-bit
  requested S-fine length and 32 bits per group of refit values.
- **Fine stage.** The prototype's section-constrained BP (exact count δ per bucket, soft one-extra-pair
  prior), with real flags.
  - Flagged sections are verified (fpv). The decoder sends a 24-bit fingerprint of its believed-common
    elements plus 8-bit hashes of its tentative uniques. The other party accepts or rejects; each
    confirmation costs 1 bit.
  - Rejected sections go to the dense pool.
- **Levels and groups.**
  - Sparse carry-over groups: delta=0 buckets whose expected hidden-pair mass is > 1 are carried; otherwise
    a 32-bit zero-bucket hash checks them.
  - Dense groups: flagged and X buckets, with l = 64·r̂, capped.
  - A new level starts in any message whose sender has a non-empty pool.
- **Message schedule.** A real event loop with alternating senders. Each message costs a 32-bit header, plus
  16 bits per component.
  - The final exchange is two 64-bit set hashes plus two 32-bit sizes, sent optimistically. The second hash
    doubles as the ACK.
  - A final hash mismatch is a *detected* failure. A wrong result with matching hashes would be a *silent*
    error; none occurred anywhere.
- **Estimates (no true counts used).** â = a(1+bias)·exp(0.1·N(0,1)), and the same for b̂: lognormal, about
  ±10% at 1σ. Everything public (l, plane sizes, priors, the fine length) comes from â, b̂, then from the refit
  values and the decoded structure.
  - Level 0 sizes its planes for (1+est_m)=1.1 times the estimated mass.
  - Fine overhead rule (`ovh_auto`): 1.6, or 1.8 when n/(â+b̂) > 200. This is a public rule computed from the
    estimates.
  - The cost of the a/b estimator itself (e.g. a strata/IBLT estimator) is **not charged**.

## Commands

All scripts are in `runs/`. Run them from inside `runs/` (in WSL: `bash <script>`), or from Windows as
`MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu -- bash /mnt/c/.../cf/runs/<script> 2>&1 | tr -d '\0'`.
Each script finds the study folder itself and writes into `runs/`.

- Code: `cf2.cpp` (the simulator); `de_cf.py` (density evolution for the column-weight mixes).
- Runners (in `runs/`):
  - Build: `b2.sh` (g++ 13, `-O3 -march=native -std=c++17`, output to `/tmp/cs/cf/cf2`).
  - Final runs: `final_all.sh` runs these three in order:
    1. `hl_all2.sh`, which calls `hl.sh` with the frozen config and appends to `headline.jsonl`, `est.jsonl`,
       `scale.jsonl` and `asym.jsonl`.
    2. `c2.sh`: coarse only, appends to `coarse.jsonl`.
    3. `old.sh`: the round4 binary (built by `../round4/runs/build.sh`), appends to `old.jsonl`.
  - Tuning scripts kept (seeds 301–306 only): `r3.sh` and `r7.sh` (fine overhead scan). Both print to the
    console only; no output file is kept.
- Results (in `runs/`): `headline.jsonl`, `est.jsonl`, `scale.jsonl`, `asym.jsonl`, `coarse.jsonl`, `old.jsonl`;
  `verify5_cf.jsonl` (fresh-seed re-run, written by `../verify/verify5.sh`).
- Tools: summarize with `python ../s2.py <name>.jsonl` (prints per-level breakdowns).
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text.
  - Not kept: the console output final_all.out (`s2.py` prints the same from the jsonl files).
  - Not kept: the tuning scripts r5.sh (single-trial verbose trace), r6.sh, r8.sh, r9.sh, c1.sh and tune.jsonl.
  - Not kept: the superseded first final round (seeds 7001–7009, fixed ovh, ctop_max=3), *_v1.jsonl and hl_all_v1.out.

Seeds: tuning used 301–306 and 401+. Reported runs use 8001–8010 for cf2 (config frozen before they ran) and
7011–7012 for the old protocol.

## Headline table (frozen config)

KB is averaged over all trials, failures included. "det" means detected failure (final hash mismatch);
"cab" means coarse abort.

| case | config | seed | KB | x LB | msgs mean | msgs hist | ok/trials | det / cab | silent |
|---|---|---|---|---|---|---|---|---|---|
| **n=1e5, 1000 vs 1000** | ovh 1.6 | 8001 | **4.549** | **2.250** | 7.07 | 6:88 7:49 8:49 9:1 10:7 11:2 12:2 13:2 | **200/200** | 0/0 | 0 |
| same | (repeat, other seed) | 8008 | 4.565 | 2.258 | 7.08 | 6:19 7:14 8:10 9:2 10:3 | 47/48 | 1/0 | 0 |
| est_sd=0 (exact a,b) | | 8002 | 4.546 | 2.249 | 6.96 | 6:17 7:18 8:12 10:1 | 48/48 | 0/0 | 0 |
| est_sd=0.1 | | 8002 | 4.531 | 2.241 | 7.44 | | 47/48 | 0/1 | 0 |
| est bias +20% | | 8002 | 4.697 | 2.323 | 6.88 | 6:19 7:16 8:13 | 48/48 | 0/0 | 0 |
| est bias −10% | | 8002 | 4.521 | 2.236 | 9.06 | 6:8 ... 16:2 | 48/48 | 0/0 | 0 |
| est bias −20% | | 8002 | 4.582 | 2.266 | **13.25** | 7:1 ... 18:2 | 47/48 | 0/1 | 0 |
| n=20000, 200 vs 200 | ovh 1.6 | 8003 | 1.127 | 2.792 | 7.26 | 5:18 6:65 7:47 8:34 ... 15:1 | 193/200 | 7/0 | 0 |
| n/d=20 (n=40000, 1000/1000) | ovh 1.6 | 8005 | 4.119 | 2.432 | 7.19 | | 47/48 | 0/1 | 0 |
| n/d=1000 (n=2e6, 1000/1000) | ovh 1.8 | 8006 | 6.548 | 2.112 | 6.90 | 6:25 7:8 8:13 10:1 11:1 | 46/48 | 1/1 | 0 |
| n=1e6, 10000 vs 10000 | ovh 1.6 | 8004 | 43.151 | 2.133 | 8.17 | 6:1 7:3 10:1 12:1 | 6/6 | 0/0 | 0 |
| 500 vs 1500 | | 8008 | 4.384 | 2.220 | 7.02 | | 48/48 | 0/0 | 0 |
| 200 vs 2000 | | 8007 | 4.524 | 2.224 | 7.06 | 5:4 6:17 7:13 8:9 10:3 12:2 | 48/48 | 0/0 | 0 |
| 100 vs 1900 | | 8009 | 4.029 | 2.183 | 6.46 | 5:16 6:15 ... | 48/48 | 0/0 | 0 |

There were **zero silent errors in every run** (about 1,100 cf2 trials in the final set, plus about 1,000 in
the v1 and tuning sets). Detected failures and aborts would need a restart, whose cost is not added to KB.

Superseded first final round (v1: fixed ovh 1.6, linear top-ups, ctop_max=3; seeds 7001-7009; files removed):
sym1k ovh 1.5 193/200 4.541 KB, ovh 1.6 197/200 4.524 KB; est_sd0 46/48 4.654 KB; est_sd0.1 45/48 4.565 KB;
bias+0.2 48/48 4.643 KB; bias-0.2 14/48 (33 coarse aborts); n=20000 200 vs 200 172/200 1.262 KB (3.129x);
n/d=20 37/48 5.167 KB (3.050x); n/d=1000 45/48 17.152 KB (5.532x); 10000 vs 10000 4/6 41.768 KB (2.064x);
200 vs 2000 46/48 4.512 KB; 500 vs 1500 48/48 4.306 KB; 100 vs 1900 46/48 3.982 KB.

Headline cost breakdown, per trial (KB):

| item | KB |
|---|---|
| level-0 coarse | 1.407 |
| level-0 signs | 1.117 |
| level-0 fine (each way 0.603) | 1.206 |
| flags | 0.026 |
| flag verification | 0.097 |
| level 1 (coarse 0.263, signs 0.183, fine 0.12) | ≈0.58 |
| later levels and hashes | the rest |

The headline averages 2.95 levels per trial. Flags at level 0: 20.4 per trial, 0.12 verification failures.

## Coarse Slepian-Wolf message: real vs modelled

The prototype charged 1.05x the empirical entropy of δ. Real cost (level 0, 200 trials, seed 8010, coarse
only including NACK/top-up rounds; `coarse.jsonl`):

| estimates | /H_model | /H_empirical | NACK rate | rows p0/p1/p2 vs H_model |
|---|---|---|---|---|
| exact a,b (est_sd=0) | 1.159 | 1.232 | 0.00 | 7667/2949/243 vs 6756/2543/136 |
| est_sd=0.1 (+10% margin) | 1.160 | 1.236 | 0.09 | 7918/2954/230 vs 6978/2547/129 |

- In full runs the level-0 coarse cost is 1.161x H_model and 1.241x H_empirical.
  - H_model is the entropy of the public Skellam model at the estimated rates.
  - H_empirical is the entropy of the realised δ histogram. It is smaller, so it is the stricter yardstick.
- **The 1.12x target is not met.** Per plane against H_model:
  - plane 0 ≈ 1.13 (DE threshold 1.106; finite-length loss)
  - plane 1 ≈ 1.16
  - plane 2 ≈ 1.6–1.8 (tiny plane; BP needs ≈1.6x+8)
- Later levels are much worse relative to their entropy (1.5x at level 1, 10x+ at level 2). They are small,
  so this costs about 0.3 KB in total.
- Wrong deltas: every coarse decode is checked by the 32-bit coarse hash. Decodes that are wrong but
  self-consistent (an OSD false solution was seen on seed 301 before the safety margins) become NACKs. The
  final set hash catches anything else. None reached a silent error.

## Estimate error and the cost of being off by 20%

- Model: lognormal multiplicative error with σ=0.1 (±10% at 1σ), independent for a and b, plus an optional
  common bias. Level 0 sizes for 1.1x the estimates. Later levels use the protocol's own refits.
- Exact estimates (4.546 KB) and σ=0.1 (4.531 KB) cost the same in bytes. σ=0.1 adds about 0.5 messages on
  average (NACKs) and caused one abort.
- **+20% bias** (overestimate): +0.15 KB (+3.3%), with no extra messages.
- **−20% bias** (underestimate): about the same bytes (+0.03 KB), but the planes are undersized.
  - It needs 2–4 geometric top-ups, which take the mean from 7 to **13.25 messages** (max 18).
  - With the earlier linear top-ups (3 × 6%, ctop_max=3) it aborted 33/48 (v1, seed 7002). That is why the
    frozen config uses geometric top-ups and ctop_max=5.
- **−10% bias:** 9.06 messages.
- Underestimates are the expensive direction. An estimator that errs high, or a larger est_m, would trade
  bytes for messages.

## Message schedule

Measured traces (verbose, seed 302) show the minimum schedule:

| message | sender | content |
|---|---|---|
| t1 | A | level-0 coarse |
| t2 | B | level-0 signs, plus level-1 coarse |
| t3 | A | level-0 S-fine, level-1 signs, level-2 coarse |
| t4 | B | level-0 R-fine and decisions/flags, ... |
| t5 | A | verification and confirmations, first set hash |
| t6 | B | second hash (the ACK) |

So **6 messages is the structural minimum** when anything is flagged on the second fine pass. 5 occurs only
when the last decisions land at t4 (common in the asymmetric cases: 16/48 at 100 vs 1900).

- Headline: 6 messages in 44%, ≤7 in 68.5%, ≤8 in 93%. The maximum was 13.
- 8+ messages come from a coarse NACK (+2 messages) or a later-level flag that needs its own verification
  round trip.
- **The targets "typically 5, never more than 7" are not met.**
  - To get 5, level 0's fine stage would need to finish in one direction. That means R decodes without a
    sketch of its own, using the hash-guided finish idea below.
  - To guarantee ≤7, there must be no NACK, so coarse rows would have to carry ≈ +6% (about +85 B).

## Fine stage

- Headline (ovh 1.6): fine rows / information bit = (0.603+0.603)/0.749 = **1.61**. Including flags and
  verification it is **1.78**.
- Unflagged wrong decisions: 0 in 200 trials at the headline. They are nonzero in harder cases:
  - 0.085 per trial at n=20000 (200 vs 200)
  - 0.021 per trial at n/d=1000
  - 0.021 per trial at seed 8008

  All of these were caught by the final hash (detected failures), never silent.
- **The 1.3 rows/bit target is not met.** Below ovh 1.5 the prototype BP falls off a cliff (`r7.sh`, seed
  301, 48 trials) [no result file is kept for this table: `r7.sh`, which calls `r3.sh`, prints to the
  console only; `OV="1.5 1.45 1.4" bash r7.sh` recomputes it]:

| ovh | ok | flagged/trial | unflagged wrong/trial | KB |
|---|---|---|---|---|
| 1.5 | 48/48 | 22.9 | 0.000 | 4.505 |
| 1.45 | 35/48 | 250 | 1.25 | 5.81 |
| 1.4 | 10/48 | 1389 | - | 12.5 |
| 1.35 / 1.25 / 1.15 | 13 / 38 / 45 of 48 | ~1700 (everything flagged) | - | 14.5–15.0 |

  - ovh 1.5 was 193/200 on fresh seeds 7001 (4 detected, 3 aborts); ovh 1.6 was 197/200. That is why the
    frozen config uses 1.6. (v1 round, files not kept; see the v1 paragraph under the headline table.)
  - At n/d=1000, ovh 1.5–1.6 collapses: 10/24 ok and 16.5 KB at 1.6, against 23/24 and 6.56 KB at 1.8 (seed
    305). That is why ovh_auto uses 1.8 above n/d=200.

  Tuning checks (tune.jsonl, removed; tuning seeds 302-305): ovh 1.6/1.8/2.0 at n=20000 200 vs 200: 94/96
  1.086 KB, 95/96 1.103 KB, 95/96 1.131 KB; at n/d=20: 48/48 4.113, 4.198, 4.288 KB; at n/d=1000: 10/24
  16.54 KB, 23/24 6.557 KB, 23/24 6.899 KB. Seed 302: base 48/48 4.547 KB 6.83 msgs; bias -0.2 before
  geometric top-ups 32/48 3.416 KB; with ctop_max=5 bias -0.2 48/48 4.619 KB 12.31 msgs, bias -0.1 48/48
  4.514 KB 8.29 msgs.
  - The ideas from the brief were not implemented: DE-designed fine mixes, a better flag rule, and
    hash-guided finish. This is the largest remaining lever: at 1.3 rows/bit the headline would save ≈0.37 KB.

## Asymmetry crossover vs the old (round4) protocol

Old protocol figures:
- Honest, from `../ROUND4.md`: sym 5.600 KB / 10.25 msgs; asym 3.601 KB / 10.75 msgs (flattering 5.03 and
  3.20).
- New runs in `old.jsonl`, round4 binary, honest accounting (d estimated, retries charged), seeds
  7011/7012 × 8 trials, best of its sym and asym-mix points (the sym point was better at both ratios).

| a:b | CF (cf2) KB / xLB / msgs | old honest KB / msgs | winner |
|---|---|---|---|
| 1000:1000 (1:1) | 4.55 / 2.25 / 7.07 | 5.60 / 10.25 | **CF, −19%** |
| 500:1500 (1:3) | 4.38 / 2.22 / 7.02 | 4.89 / 9.6 | **CF, −10%** |
| 200:2000 (1:10) | 4.52 / 2.22 / 7.06 | 3.60 / 10.75 (flattering 3.20) | **old, +26%** |
| 100:1900 (1:19) | 4.03 / 2.18 / 6.46 | 3.64 / 7.5 | **old, +11%** |

- **Crossover:** about 1:4.5 (log-linear interpolation between 1:3 and 1:10). CF uses fewer messages at every
  ratio: 6.5–7.1 against 7.5–10.8.
- CF's cost is nearly flat in the ratio (about 2.2x LB). The old protocol benefits from asymmetry.
- CF's asymmetric loss is mainly the sign message: 1.33 KB at 200 vs 2000, because l scales with a+b. The
  bflags=0 variant of the prototype (one-sided flags) is **not implemented** in cf2 (and the prototype
  cfsim.cpp is not kept).
- Caveat: the old protocol's "success" field shows some first-attempt failures (7/8 on one seed); its h_KB
  already charges their retries.

## Failures and negative results (plain)

- Coarse overhead: 1.16x H_model / 1.24x H_empirical, against the 1.12 target and the prototype's 1.05.
- Fine stage: 1.61 rows/info bit, against the 1.3 target. There is a cliff at ovh ≤ 1.45.
- Messages: mean 7.07 and max 13 at the headline, against "typically 5, never more than 7". 6 is the
  structural minimum of this schedule.
- Detected failures:
  - 7/200 at n=20000 (200 vs 200); the fine stage is less reliable at small d
  - 1–2 per 48 at n/d=20, n/d=1000 and seed 8008
  - coarse aborts at about 1/48 in several runs

  The protocol would need a restart for these; the restart is not charged.
- Underestimating a,b by 20% roughly doubles the message count.
- n/d=1000 needs ovh 1.8, chosen by a rule tuned on seed 305 (not a reported seed).

## Caveats

- These are emulated as exact (no false accept is possible in the simulator):
  - the 32-bit coarse hash
  - the 32-bit zero-bucket hash
  - the 24-bit fpv fingerprint and 8-bit tentative hashes
  - the final 64-bit set hashes

  Real false-accept rates are about 2^-24 per verified flag, which matters at ~20 flags per trial. A
  wrong flag acceptance would usually still be caught by the final hash.
- The cost of the a/b estimator is not charged. In practice this is a strata estimator of a few hundred
  bytes, or a coarse sketch exchanged in message 0, which would add 1 message.
- The fine-stage BP is the prototype's. Its "info" accounting (log2 of section choices) is the prototype's
  convention.
- The DE mixes were designed for the asymptotic plane channels at λ=0.1/0.1. They are not re-designed per
  ratio.
- Mean KB includes failed trials, at their cost up to failure.

## Best open ideas

1. **Fine stage below 1.5x**: DE-designed fine column mixes; flag only by a posterior-margin rule; a
   hash-guided finish, where R uses short per-section hashes instead of its own sketch. This would also
   remove a message and make 5 messages typical.
2. **Shrink the sign message (1.1 KB, about 80% of coarse).** Code the signs jointly with plane 1, or send
   only the signs the fine stage needs (sections with |δ|≥1 and mixed sign).
3. **Joint multi-plane decoding** (one BP over δ instead of planes 0/1/2 in sequence) to get coarse from
   1.16x toward the DE threshold (~1.11x). Interactive ±2 resolution instead of plane 2.
4. **Asymmetry.** Scale l with min(a,b) and one-sided flags (bflags=0), to recover the old protocol's
   advantage at 1:10.
5. **Message count.** A proactive 6% coarse margin to kill NACKs (cost ≈ +85 B), and merge the final hash
   into the verification message.

## Files behind the numbers

All result files are in `runs/`. The simulator is `cf2.cpp`, built by `runs/b2.sh`; `python ../s2.py <name>.jsonl`
prints a result file from inside `runs/`.

- Headline 4.549 KB = 2.250x LB, 7.07 messages, 200/200 at 1000 vs 1000 -> `runs/headline.jsonl`
  -> `runs/hl_all2.sh` (calls `runs/hl.sh`; `runs/final_all.sh` runs it).
- Estimated or exact sizes (4.531 / 4.546 KB), bias ±10-20% rows (13.25 messages at −20%) -> `runs/est.jsonl`
  -> `runs/hl_all2.sh`.
- Scale and asymmetry rows, including 10000 vs 10000 at 43.151 KB = 2.133x -> `runs/scale.jsonl`, `runs/asym.jsonl`
  -> `runs/hl_all2.sh`.
- Coarse message 1.16x H_model, 1.23x H_empirical -> `runs/coarse.jsonl` -> `runs/c2.sh`.
- Asymmetry crossover with round4 at about 1:4.5 -> `runs/old.jsonl` (old protocol) and `runs/asym.jsonl`
  -> `runs/old.sh` (round4 binary from `../round4/runs/build.sh`).
- Fine-stage cliff below ovh 1.5 (48/48 at 1.5, 35/48 at 1.45, 10/48 at 1.4) -> no result file kept
  -> `runs/r7.sh` (calls `runs/r3.sh`; prints to the console).
- Independent re-run on fresh seeds 9101/9102: 4.565 KB (2.258x) 48/48 and, at 200 vs 2000, 4.448 KB (2.187x)
  24/24 -> `runs/verify5_cf.jsonl` -> `../verify/verify5.sh` (calls `runs/hl.sh`).
- The v1 round and the tuning checks (seeds 302-305) are recorded in the text above; their files are not kept.
