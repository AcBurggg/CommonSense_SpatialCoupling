# irregular: lower the load per counter through the graph (round 4)

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`, and the verifier's re-runs in `verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

`sim.cpp` is a copy of `../round3/sim.cpp` with two opt-in graph levers. With both off it reproduces
round3 field for field. Everything here was tuned on seed 1 only. Final numbers are 8 trials on each
of seeds 7, 13 and 424242, all from this binary.

- **`kdist=d1:w1,d2:w2,...`: irregular per-element degree.** Each element's degree is a public
  function of its key: a salted hash is mapped through the CDF of the mix. The element then takes
  the first d rows of its usual row stream. Both parties can compute the degree of any element, so
  this is honest.
  - The instance and both parties now use CSR edge storage (`Instance::off/dg`, `Party::loff/eown`).
  - Every model that used k now uses the public mean degree kavg: mu_a and mu_b (SW priors and
    sw_bp noise), the row mass, and the exact noise mass T = kavg*d_own - sum(w).
- **`rowsplit=f:a`: row-irregular graph** (design a', added because (a) failed). The first round(f*l)
  rows are a public block that gets edges 0..a-1 of every element; the other rows get the rest.
  - The two blocks have different per-row loads. Per-row entropy is concave in the load, so the
    first message's entropy falls.
  - The SW priors, the plane entropies that size the syndromes, and Bob's sw_bp noise use the
    per-block public mass. noise=exact already used the per-row mass.
- **(b) The bt decoder re-tune** uses existing flags only.
- **(c) A plane-0 syndrome code** is ruled out by arithmetic (see the end); not implemented.
- **Not supported:** `mp` and `r1sw` refuse kdist and rowsplit. Neither is in the stack.

## Bottom line

KB is first + r1 + rest, averaged over successful trials (the inherited convention). The breakdown
is first / r1 / r2 / later, where later includes verification (shown separately as "ver").

| case | config | KB per seed (7 / 13 / 424242) | mean | x LB | rounds | ok | first / r1 / r2 / later (ver) |
|---|---|---|---|---|---|---|---|
| sym | round3 best, this binary | 5.043 / 5.150 / 5.077 | 5.090 | 2.52 | 7.79 | 24/24 | 2.735 / 1.533 / 0.377 / 0.445 (0.135) |
| sym | **(b) bt re-tune: `bt_warm=0 float_prior=0.5`** | **5.015 / 5.091 / 5.061** | **5.056** | **2.50** | **7.50** | 24/24 | 2.735 / 1.533 / 0.377 / 0.410 (0.129) |
| sym | (b) at ratio 6.25 (`bt_warm=0`) | 5.099 / 5.126 / 5.080 | 5.102 | 2.53 | 6.25 | 24/24 | 2.794 / 1.564 / 0.378 / 0.366 (0.122) |
| sym | (a) best mix `kdist=4:0.9,5:0.1` + (b) | 5.071 / 5.083 / 5.143 | 5.099 | 2.52 | 6.63 | 24/24 | 2.748 / 1.558 / 0.389 / 0.405 (0.137) |
| asym | round3 best (ratio 5.5), this binary | 3.315 / 3.311 / 3.311 | 3.312 | 1.63 | 4.58 | 24/24 | 2.703 / 0.551 / 0.028 / 0.031 (0.007) |
| asym | regular k=4, ratio 4.5 (re-tune only) | 3.140 / 3.125 / 3.127 | **3.131** | **1.54** | 8.08 | 24/24 | 2.426 / 0.507 / 0.102 / 0.095 (0.052) |
| asym | **(a) `kdist=4:0.5,5:0.5`, ratio 4.5 (robust)** | 3.169 / 3.225 / 3.194 | 3.196 | 1.57 | 8.71 | 24/24 | 2.559 / 0.564 / 0.044 / 0.029 (0.009) |
| asym | (a) `kdist=4:0.9,5:0.1`, ratio 4.5 | 3.161 / 3.158 / 3.164 | 3.161 | 1.56 | 8.29 | 24/24 | 2.451 / 0.520 / 0.095 / 0.095 (0.056) |

There are no silent errors and no detected failures in any final row.

- **Symmetric: the graph lever (a) is negative.** No degree mix and no row split beats regular k=4.
  The only gain is the bt re-tune (b):
  - 5.090 -> 5.056 KB (-0.034 KB, -0.7%) and 7.79 -> 7.50 rounds;
  - it wins on all three seeds (-0.028 / -0.059 / -0.016);
  - small-scale stress improves from 126/128 to 128/128.

  The gain is small and close to the seed-to-seed spread (about 0.1 KB). All of it is in the
  later messages and verification. The first message and r1 are bit-identical, because Bob's first
  decode does not change.
- **Asymmetric: the lever moves the cliff, not the cost.** Lowering the ratio from 5.5 to 4.5 gives
  -5.5% (3.131 KB) with regular k=4, but 4.5 is one step above a hard cliff:
  - regular k=4 at 4.25: 0/8 at full scale on seed 1, and 61/128 in the small-scale stress;
  - with the 4/5 mix (kavg 4.5), 4.25, 4.0 and 3.75 are all 8/8 at full scale, and 4.25 is
    128/128 in the stress test.

  The mix costs +0.065 KB at 4.5 (3.196 KB, -3.5% vs round3). It buys a working range at least
  0.75 ratio wide below the operating point.
- **Rounds:** every asymmetric point at 4.5 needs about 8-9 rounds, against 4.6 at 5.5.

## Reproduction (new flags off == round3)

- `repro.sh` / `final.sh repro` run 5 small-scale configs (seed 1) from the round3 binary and from
  this one: the sym stack, the asym stack, plain bp defaults, mp defaults and jd at k=4. Each config
  matches on all 176-177 shared keys with 0 differences, both before and after the rowsplit edit
  (`repro.jsonl`).
- Round3's best sym and asym commands, run from this binary on seeds 7 / 13 / 424242, match
  `../round3/runs/final.jsonl` (`sym_combo`, `asy_combo`) on all 176 shared keys with 0 differences, on
  every seed (`python ../report.py` prints the check; its saved printout report.txt is not kept).
- Round3's stress point reproduces as well: 126/128, 2 detected, 0 silent.

## Stress (n=20000, 2 x 64 trials, seeds 5 and 6; `stress.jsonl`)

| point | ok | detected | silent | KB (small) | rounds |
|---|---|---|---|---|---|
| sym round3 best (ratio 6.0) | 126/128 | 2 | 0 | 1.098 | 7.98 |
| **sym bt re-tune (ratio 6.0, bt_warm=0, float_prior=0.5)** | **128/128** | 0 | 0 | 1.090 | 7.91 |
| sym bt re-tune at ratio 6.25 | 128/128 | 0 | 0 | 1.091 | 7.30 |
| sym kdist=4:0.9,5:0.1 + bt re-tune | 128/128 | 0 | 0 | 1.099 | 7.39 |
| asym round3 best (ratio 5.5) | 128/128 | 0 | 0 | 0.708 | 5.20 |
| asym regular k=4, ratio 4.5 | 128/128 | 0 | 0 | 0.675 | 8.97 |
| **asym kdist=4:0.5,5:0.5, ratio 4.5** | **128/128** | 0 | 0 | 0.689 | 9.88 |
| asym kdist=4:0.9,5:0.1, ratio 4.5 | 128/128 | 0 | 0 | 0.682 | 9.34 |
| asym regular k=4, ratio 4.25 (margin check) | **61/128** | 67 | 0 | 0.745 | 13.25 |
| asym kdist=4:0.9,5:0.1, ratio 4.25 | 109/128 | 19 | 0 | 0.654 | 10.00 |
| asym kdist=4:0.5,5:0.5, ratio 4.25 | **128/128** | 0 | 0 | 0.680 | 12.15 |

Every chosen point passes the gate: at least 126/128 and 0 silent errors.

## (a) Irregular per-element degree: thresholds and cost (seed 1, 8 trials, round3 bt knobs)

Threshold = the lowest ratio tested with 8/8. Load = kavg (dA+dB) / l. The full grid is in
`runs/results.jsonl`; `python ../report.py` prints it (the saved printout report.txt is not kept).

**Symmetric (dA = dB = 1000):**

| mix | kavg | threshold (8/8) | below it | KB at the best ratio | first / r1 / later | suspects |
|---|---|---|---|---|---|---|
| regular k=4 | 4.00 | 5.5 (load 0.73) | 5.0: 4/8 | **5.102 (r6.0)**; 5.079 (r6.25) | 2.726 / 1.532 / 0.844 | 23.5 |
| 4:0.9,5:0.1 | 4.10 | <= 5.5 | not tested | 5.095 (r6.0) | 2.744 / 1.560 / 0.791 | 20.9 |
| 4:0.5,5:0.5 | 4.50 | <= 5.0 (load 0.90) | not tested | 5.294 (r5.5) | 2.709 / 1.588 / 0.997 | 34.8 |
| 4:0.8,6:0.2 | 4.40 | <= 5.0 | not tested | 5.277 (r6.0) | 2.814 / 1.628 / 0.835 | 28.9 |
| 4:0.85,8:0.15 | 4.60 | <= 5.0 | not tested | 5.391 (r6.0) | 2.859 / 1.670 / 0.862 | 29.8 |
| 4:0.95,12:0.05 | 4.40 | <= 5.5 | not tested | 5.292 (r6.0) | 2.814 / 1.622 / 0.856 | 26.1 |
| 3:0.05,4:0.95 | 3.95 | <= 6.0 | not tested | 5.330 (r6.0) | 2.714 / 1.529 / 1.087 | 39.9 |
| 3:0.2,4:0.8 | 3.80 | 6.0 | 5.5: 3/8 | 5.344 (r6.5) | 2.830 / 1.543 / 0.971 | 27.8 |
| 3:0.25,4:0.5,6:0.25 | 4.25 | 6.0 | 5.5: 7/8 | 5.346 (r6.0) | 2.802 / 1.595 / 0.949 | 33.9 |
| 3:0.5,5:0.5 | 4.00 | 7.0 | 6.5: 7/8 | 5.383 (r7.0); 5.31 at 6.5 with 7/8 | 3.022 / 1.649 / 0.712 | 21.5 |
| 3:0.8,8:0.2 | 4.00 | > 7.0 | 7.0: 5/8, 6.0: 0/8 | - | | |

**Asymmetric (dA = 200, dB = 2000):**

| mix | threshold (8/8) | KB at 4.5 | at 5.0 | at 5.5 |
|---|---|---|---|---|
| regular k=4 | 4.5 (4.25: 0/8) | 3.165 | 3.401 | 3.291 |
| 4:0.9,5:0.1 | 4.5 (4.25: 5/8) | 3.150 | 3.303 | 3.322 |
| 4:0.5,5:0.5 | <= 3.75 (3.75: 3.350, 4.0: 3.173, 4.25: 3.204) | 3.197 | 3.330 | - |
| 4:0.8,6:0.2 | <= 4.0 (3.168) | 3.215 | 3.333 | - |
| 4:0.85,8:0.15 | <= 4.5 | 3.291 | - | - |

**Mechanism.** The diagnostics are the `first_dec` field: per degree, after each party's first
decode, own uniques / committed / false commits. Truth is used only for labelling.

1. **A degree-d element costs d units of load, and every message is priced by the load.** At a
   fixed ratio, the first message, r1 and r2 all grow with kavg. Higher-degree elements are decoded
   better:
   - sym 4:0.85,8:0.15 at ratio 6: Bob commits 98% of his degree-8 uniques against 79% of his
     degree-4 ones;
   - with 4:0.9,5:0.1: 89% (degree 5) against 82% (degree 4).

   But the extra edges raise the load on every row, which lowers the degree-4 recall (79.5% against
   81.5% for regular k=4) and makes every message more expensive. Net, every mix with kavg > 4
   costs more at the same ratio, and at the same load it needs a larger l.
2. **Degree-3 elements are hallucination magnets.** Commons outnumber uniques 100:1, and a degree-3
   common needs only 3 coincidences to look like a unique.
   - With only 5% degree-3 elements, the false-commit rate per degree-3 common is about 2x
     (Bob, 7.2 of 5000) and 4x (Alice, 16.8 of 5000) the degree-4 rate. Suspects go 23.5 -> 39.9
     and the cost +0.23 KB.
   - Mixes that pay for a high-degree tail with degree-3 elements (3/5, 3/8, 3/4/6) are worse than
     regular k=4 at every ratio, and 3:0.8,8:0.2 does not converge below ratio 7.
3. **Why the LDPC intuition does not carry over to the symmetric case.**
   - Irregular LDPC codes win through a decoding wave: high-degree variables become reliable first
     and peel their checks for the low-degree ones.
   - In the symmetric first decode, Bob's dominant impairment is Alice's 1000 undecoded uniques,
     which he cannot peel in that decode. It is Poisson noise, mean 0.33 per row at k4/r6. So the
     decode is noise-limited, not interference-limited. Committing the high-degree elements removes
     little of what blocks the low-degree ones, and no wave forms. This is the same mechanism that
     defeats spatial coupling in the two-way case.
   - The equilibrium threshold does move: regular k=4 fails at 5.0, the kavg 4.4-4.6 mixes pass.
     But the cost there (5.67-5.79 KB) is dominated by hallucination pairs and slow ping-pong:
     70-77 suspects and later messages above 1.0 KB.
4. **In the asymmetric case the decode is interference-limited, and the mix does help.** Bob's
   noise comes from only 200 Alice uniques (mu = 0.07-0.09 per row). What limits him is his own
   2000 uniques.
   - At ratio 4.5, the 4/5 mix decodes 1987/2000 with 1.1 false commits in Bob's first decode,
     against 1946/2000 with 14.4 false for regular k=4.
   - The working range extends from 4.5 down past 3.75.
   - The first message at a given ratio is about 5% larger (load 1.0 against 0.89), so the bytes
     at the cheapest robust point are a wash. The gain is margin.

## (a') Row-irregular graph (`rowsplit`), symmetric, seed 1

| design (light block f, edges a into it) | loads light / heavy | predicted entropy of y | KB at r6.0 | ok | first | suspects |
|---|---|---|---|---|---|---|
| regular | 0.667 / 0.667 | 1.000 | 5.102 | 8/8 | 2.726 | 23.5 |
| f=0.4, a=1 | 0.42 / 0.83 | 0.978 | 5.227 | 8/8 | 2.698 | 30.5 |
| f=0.3, a=2 | 1.11 / 0.48 | 0.965 | 5.415 | 8/8 | 2.697 | 43.0 |
| f=0.5, a=1 | 0.33 / 1.00 | 0.943 | 5.854 (7/8); 5.487 at r6.5 | 7/8 | 2.677 | 72.6 |
| f=0.6, a=1 | 0.28 / 1.25 | 0.892 | - | 0/8 | 2.623 | 123 |

**Negative.** The first message shrinks only about a third as much as the entropy predicts
(-0.05 KB against about -0.16 KB at f=0.5): most of the concavity gain is in plane 0 (parity), which
is sent raw. Decoding also degrades quickly. An element has effectively only k - a informative
edges in the heavy block, plus a in a block that is cheap but carries little evidence, so suspects
and later messages grow far faster than the first message shrinks.

## (b) bt decoder re-tune at k=4 (regular, seed 1)

| knob | sym r6.0 KB | effect |
|---|---|---|
| round3 (bt_margin 3, margin_first = margin, float_prior 0.3, bt_warm 1, sa_float 1, bp_damp 0.5) | 5.102 | |
| bt_margin 0.5 / 2.0 / 2.5 | 5.127 / 5.102 / 5.102 | |
| bt_margin 3.5 / 4.5 / 8 / 15 | 5.093 (all identical) | the margin does not bind above about 3.5 nats |
| bt_margin_first 1.5 / 5 | 5.102 / 5.093 | Bob's first decode never changes: r1 is bit-identical in every row |
| float_prior 0.1 / 0.5 | 5.089 / 5.085 | |
| **bt_warm=0** | **5.066** | |
| sa_float=0 | 5.287 | suspects 23 -> 65: sa_float is essential |
| bp_damp 0.3 / 0.7 | 5.131 / 5.093 | |
| **bt_warm=0 float_prior=0.5** | **5.059** (bt_margin 8 added: 5.057) | chosen |
| bt_warm=0 at ratio 5.75 / 6.25 | 5.079 / 5.065 (6.25 rounds) | |
| sym r5.5: margin 1 / 8 / margin_first 8 / float_prior 0.1 | 5.400 / 5.423 / 5.423 / 5.316 (7/8) | nothing rescues 5.5 |
| asym r5.5: bt_warm 0, float_prior 0.5, margin 8 | 3.291 (all identical) | the asym decode is already clean |

- **Mechanism.** The bt search's verified commits in each party's first decode are insensitive to
  every knob, because the margins of true commits are far above 3 nats and those of false ones far
  below. What changes is the later decodes:
  - **bt_warm=0** lets the search drop earlier commits that BP no longer supports. Without it, a
    committed ghost stays the search's starting point, so it is mirrored and becomes an S_A suspect
    (21 vs 23.5).
  - **float_prior 0.5** lets floating mirrors explain more of the other side's ghosts.
- **The gain is tiny, -0.7%.** At k=4 the bt decoder had little left to give.

## (c) Plane-0 syndrome code: ruled out by arithmetic

Parity of y under Skellam(load/2, load/2):

| load | P(y even) | H0 (bits/counter) | max saving at alpha 1.03 |
|---|---|---|---|
| 0.60 | 0.651 | 0.934 | 0.039 |
| **0.667 (k4 r6)** | 0.632 | **0.949** | 0.022 -> 270 bits = **0.033 KB** |
| 0.75 | 0.612 | 0.964 | 0.007 |

- Bob has no side information on plane 0 beyond the Skellam prior: sw_bp needs a view of y mod 2,
  which is what plane 0 is.
- The code would have to run at m/n of about 0.97-0.98. Plane 1's finite-length margin at n = 12000
  is alpha 1.06, and at that margin the syndrome is larger than the raw plane.
- So the prize is at most about 0.03 KB at the operating load, and in practice zero.

## Reproduce

All scripts run in WSL, from inside `runs/` (for example `bash final.sh sym`); they find the study
folder from their own location.

- **Code:** `sim.cpp` is round3's source with this lever's changes to BP, the protocol and the
  diagnostics, the kdist parsing and rowsplit.
- **Build:** `runs/build.sh`. It builds `/tmp/cs/irregular/sim` from `sim.cpp` and `r3` from
  `../round3/sim.cpp`. `final.sh repro` rebuilds `sim` from the final source.
- **Runner:** `runs/run.sh OUT TAG BIN args`. It appends `{tag, bin, args, res}` to OUT.
- **Reproduction:** `repro.sh` and `final.sh repro`, into `repro.jsonl`.
- **Seed-1 tuning, into `results.jsonl`:**
  - `sweep1.sh a|b`, `sweep2.sh`, `sweep3.sh`: degree mixes;
  - `sweep_rs.sh`: rowsplit. It ran from an interim binary `sim_rs`, which is the same source as the
    final `sim`;
  - `sweep_bt.sh a 6.0`, `sweep_bt2.sh`, `sweep_combo.sh sym|asym`: bt knobs;
  - `sweep_asym2.sh`, `sweep_asym3.sh`: asym thresholds.
  - The queue1-6.sh files only chained these scripts; they are not kept.
- **Final runs:** `final.sh sym|asym`, into `final.jsonl`. `stress.sh sym|asym` and
  `stress_cliff.sh`, into `stress.jsonl`.
- **Results** (`runs/`): `results.jsonl`, `repro.jsonl`, `final.jsonl`, `stress.jsonl`; the
  verifier's `verify/results.jsonl` (written by `verify/verify.sh` with `verify/run.sh` and
  `verify/build.sh`).
- **Tools:** `summ.py` (one line per row: `python ../summ.py final.jsonl`) and `report.py` (the
  tables of this note: `python ../report.py`) print the tables; `cmp.py` does field-for-field
  comparisons.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the chaining scripts and the saved printout of `report.py` (not kept;
  `python ../report.py` prints it again).

Best symmetric (2.50x LB):

    sim n=100000 dA=1000 dB=1000 k=4 ratio=6.0 trials=8 matrix=uniform ctx=1 first=sw sethash=1 \
      sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=0 \
      float_prior=0.5 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 \
      sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1

Best asymmetric: round3's command with `dA=200 dB=2000 sw_alpha2=0.8 max_rounds=40`, and then:
- `ratio=4.5` for the fewest bytes (3.131 KB), one step above a cliff;
- `ratio=4.5 kdist=4:0.5,5:0.5` for the robust point (3.196 KB, cliff below 3.75).

## Caveats

- **Inherited conventions:**
  - both parties know dA and dB;
  - averages cover successful trials only;
  - the verdict ack and the h(D_A) placement are uncounted;
  - hash false-accepts are emulated.
- **With kdist, the parties also use the public mean degree kavg** in the noise-mass and Skellam
  models. That is public, so it is honest. The model is approximate, since the sum over unknown
  uniques of their degrees is only kavg x d in expectation, but it is not an oracle.
- **The symmetric gain (-0.034 KB) is the size of the seed noise.** It is consistent across the 3
  final seeds and the stress, but 24 instances cannot certify it.
- **The asym "fewest bytes" point (regular k=4, ratio 4.5)** passes the stress gate (128/128), but it
  sits 0.25 above a cliff: 0/8 at 4.25 at full scale, 61/128 at small scale. This lever's
  contribution there is the 4/5 mix, which removes that cliff at +0.065 KB.
- **The asym points at 4.5 roughly double the rounds** (8-9 against 4.6).
- Thresholds marked "<=" were not probed lower. There are 8 trials per seed-1 cell, so cells near
  a cliff are noisy.
- The machine was shared, so `avg_secs` values are inflated and not comparable.
