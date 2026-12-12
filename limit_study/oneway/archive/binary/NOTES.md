# One-way binary (mod 2) sketch with spatial coupling: notes (2026-11-17)

*Layout (2026-11-23): code (`bsim.cpp`, `de.cpp`) and this note are in this folder; scripts and result files are in `runs/`, and commands are run from inside `runs/` (tools of the folder, if any, as `python ../<tool>.py`). Development runs and logs were removed after a review, so a file marked not kept below is not in the folder; its outcome is in the text.*

Setting: Alice sends `M 1_A mod 2` raw (l bits) and a 64-bit set hash. Bob runs sum-product BP on
`y = M x mod 2`, where `x = 1_{B\A}`: binary LDPC syndrome decoding of a Bernoulli(d/n) source.
Cost = `l + 64` bits (plus seed rows, when used). LB = `log2 C(n, d)`: 8087 bits at small scale
(n = 101000, d = 1000) and 80929 bits at paper scale (n = 1010000, d = 10000).
Cost / LB at paper scale: 9.25d 1.144, 9.5d 1.175, 9.75d 1.206, 10d 1.236, 10.5d 1.298, 11d 1.360.
At small scale: 10.5d 1.306, 11d 1.368, 11.25d 1.399, 11.5d 1.430.

## Headline

Confirmed on fresh seed 777 (never used for tuning). Cost = l + 64 bits.

| config | scale | l/d | cost/LB | successes | iterations avg (max) | time/trial |
|---|---|---|---|---|---|---|
| open chain, k=8, w=0.05 | paper | **10.0** | **1.236** | **8/8**, 0 silent | 235 (361) | 122 s |
| same, nearest below | paper | 9.75 | 1.206 | 6/8 | 525 (1196) | 328 s |
| open chain, kdist 3:0.3,8:0.7, w=0.10 | small | **11.25** | **1.399** | **16/16**, 0 silent | 64 (97) | 4.8 s |
| same, nearest below | small | 11.0 | 1.368 | 14/16 | 128 (673) | 6.1 s |

The paper rows are in `runs/pconf.jsonl`. The small-scale seed-777 kdist run (the two small rows, and 8/16 at 10.75d) is in `runs/small5.jsonl`; its script is `runs/small5.sh`.

Tuning-seed results with fewer trials, not confirmed: paper kdist 3:0.3,8:0.7, w=0.05: 9.75d 2/2 and
9.5d 1/2 (seed 1; `runs/pkd.jsonl`, script `runs/pkd.sh`). Paper k=8, w=0.05, 9.5d: 1/2. For comparison, the integer-counter coupled + BP scheme
is at 1.56x (CommonSense coder) or 1.28x (ideal coder), and the published scheme is at 2.31x. The binary sketch at
1.236x beats both, with no entropy coder at all.

0 silent errors in all logged trials (every run in every jsonl).

Targets were ≤ 1.30x (small) and ≤ 1.20x (paper). **The small-scale target is not met: 1.399x confirmed, and 1.368x decodes 14/16 on the fresh seed
(16/16 on tuning seed 2). The paper-scale target (1.20x) is just missed: 1.236x at 8/8, while 1.206x decodes 6/8.** Coupling at these sizes is limited by a large finite-size
gap, not by the boundary cost. Density evolution puts the asymptotic coupled threshold for k = 5,
5% window at ≤ 9.5d total (1.17x). The paper-scale simulation needs 10.5d for k = 5.

## 1. Simulator (`bsim.cpp`)

* Same RNG, seeds and instance generation as `../../theory/modq_probe.cpp` for `matrix=uniform|sc` (and
  `kdist`). New options: `matrix=ring` (a ring with a seed gap of `gfrac*W` positions whose density is
  reduced by `depth`), seed rows (`seedrows`, `seedpos`, `seedk`), `lazy` residual scheduling,
  `dest` (estimate d from the odd-parity rows), `dscale`, `giveup` (stop after that many iterations
  without a new minimum of unsatisfied checks), BP-guided guessing with backtracking (`decim`,
  `dmode`), and `verbose=2` (a spatial error profile).
* **Reproduction check** (`verify.sh` -> `verify.jsonl`, both not kept; the figures are given here): with `lazy=0`, bsim gives exactly the
  probe's `ok`, `avg_iters` and `avg_wrong` on the same seeds. Coupled k=5, w=0.10, 11d, seed 2,
  6 trials: 4/6, 570.2 iterations, 131.0 wrong for both programs. Uniform k=4, 11.5d, seed 1: 3/6,
  169.8, 335.3 for both. This was checked before the variable relabelling below. Relabelling changes
  only the order of floating-point products. On the 3-trial timing set the flooding results stayed
  identical (`timing.jsonl`, not kept; `t_flood` vs `t_flood_relabel`: res 110, 581.0 iterations).
* **Variables are relabelled by position** (sorted by window start), so a check's edges and a
  variable's rows are close together in memory. Lazy scheduling became 2.9x faster (27.9 s ->
  9.7 s per small trial). This was the main speed win.
* **Lazy/residual scheduling** (`lazy=1 eps=1e-4`): a check is recomputed only if an incoming
  message moved by > eps in the tanh domain since it was last used, and a variable only if a c2v
  moved by > 100*eps. Saturated variables freeze automatically. It does **less than hoped**. In
  the undecoded part of a coupled chain BP does not go quiet: it oscillates, and 35-40% of checks
  stay active (`diag_r10.log`, column `active`). Work is ~45% of flooding (`avg_work` = check-edge updates / E,
  in flooding iterations), and wall clock improves ~1.1-2x after relabelling. With lazy=1 and
  eps = 1e-4 the results matched flooding on every checked instance (same successes; iteration
  counts within about 5 %: in the uniform k=4 case at 11.5d, 161.8 iterations with lazy=1 against
  169.8 with flooding; from `verify.jsonl`, not kept).
* Caveat: sweeps use `giveup=300-400` (stop after that many iterations without a new minimum of
  unsatisfied checks). Every success seen took < 1200 iterations, and the stalled runs inspected sat
  at a true fixed point, but a very slow wave could be cut off. Failure counts are therefore upper bounds.
* Paper-scale run times (1 thread, shared CPU): k=5 successful trials 30-110 s; k=8 140-230 s;
  failing trials stop after `giveup=300-400` stagnant iterations (130-400 s).

## 2. Theory anchors (`de.cpp`: population dynamics, BSC-equivalent, Poisson check degrees)

Uncoupled BP thresholds (`de_unc.jsonl`, script `de_unc.sh`, N = 1e5): k=4 between 11.0 and 11.5d, k=5 between 11.0 and 11.5d,
k=6 between 11.5 and 12d, k=8 above 11.5d. These match the probe (uniform k=4/5 need about 11.5-12d).

Coupled DE, k=5, discrete chain w=4 with L = 76 (mimics a 5% window), ratio = total rows / d
including the boundary (`de_sc.jsonl`, script `de_sc.sh`): **9.0d fails, 9.5d decodes** (N = 2000 and N = 10000, 524 and 541
iterations). 10.0d and 10.5d decode faster. Necessary condition with the 5% boundary loss:
bulk ≥ 8.75d, i.e. total ≥ 9.2d. So the asymptotic coupled threshold is about 9.2-9.5d (1.14-1.17x) for k = 5.

## 3. Results

### Small scale (n = 101000, d = 1000), open chain (`matrix=sc`)

Coarse scan (`small1.jsonl`, not kept; every point is in this table; seed 1, 4 trials, giveup 300). Smallest l/d with 4/4:

| k | w=0.05 | w=0.10 | w=0.20 |
|---|---|---|---|
| 4 | >11.5 (0/4) | >11.5 (1/4) | >11.5 (0/4) |
| 5 | 11.5: 3/4 | 11.5 (11: 1/4) | 11.5: 1/4 |
| 6 | 11.5 (11: 0/4) | 11.5 (11: 3/4) | 11.5: 3/4 |
| 8 | - | 11.5 (11: 3/4) | 11.5 (11: 1/4) |

16-trial runs (`small2.jsonl`, `small4.jsonl`, and `small3.jsonl` for the 4:0.5,8:0.5 / 5:0.5,7:0.5 row; tuning seed 2). The seed-777 kdist row is in `small5.jsonl` (script `small5.sh`; see the Headline):

| config | seed | 11.0 | 11.25 | 11.5 |
|---|---|---|---|---|
| k=6, w=0.10 | 2 | 10/16 | 15/16 | 16/16 |
| k=8, w=0.10 | 2 | 12/16 | 16/16 | 16/16 |
| k=8, w=0.10 | 777 | - | 14/16 | - |
| kdist 3:0.3,8:0.7, w=0.10 | 2 | 16/16 (10.75: 13/16) | - | - |
| kdist 3:0.3,8:0.7, w=0.10 | **777** | 14/16 (10.75: 8/16) | **16/16 (64 it avg, max 97, 4.8 s)** | - |
| kdist 3:0.4,10:0.6 | 2 | 16/16 | | |
| kdist 2:0.2,8:0.8 | 2 | 9/16 | | |
| kdist 4:0.5,8:0.5 / 5:0.5,7:0.5 | 2 | | 14/16 / 14/16 | |

Ring with a partial gap, k=8 (`ring1.jsonl`, not kept; seed 2, 8 trials): w=0.1 with gfrac=0.6 gives **8/8 at 11.0**
(the open chain gives 12/16 at 11.0, same seed). gfrac 0.8 gives 5/8, and w=0.2 with gfrac 0.5 gives 5/8 at 11.0 and 7/8 at 11.25.
This is a small gain at most and was not confirmed on a fresh seed.

Nothing at or below 10.5d decoded in any configuration. Coupling buys about 0.5-1d over uncoupled
(12d) at this size.

### Paper scale (n = 1010000, d = 10000), open chain

Scan (`pscan1.jsonl` and `timing.jsonl`, not kept; every point is in this table; the k=5, w=0.05, 10.0 run is `diag_r10.log`; seed 1, 1-2 trials):

| k | w | 9.5 | 9.75 | 10.0 | 10.25 | 10.5 | 11 |
|---|---|---|---|---|---|---|---|
| 5 | 0.03 | | | | 1/2 | 2/2 | |
| 5 | 0.05 | | | 0/1 (stalls at 36% decoded) | | 1/1 (165 it) | 1/1 (103 it) |
| 5 | 0.10 | | | | 1/2 | 2/2 (131 it) | |
| 8 | 0.03 | 0/2 | 0/2 | | | | |
| 8 | 0.05 | 1/2 (704 it) | | 2/2 (293 it) | | | |
| 8 | 0.10 | 0/2 | | | | | |
| 10 | 0.05 | 0/2 | | | | | |

Confirmation on the fresh seed 777 (`pconf.jsonl`, 8 trials):

| config | 9.75 | 10.0 |
|---|---|---|
| k=8, w=0.05, seed 777 | 6/8 (it 291,888,1196,574,277,381,307,288; 2 stalled) | **8/8** (it 209-361) |

## 4. Why coupling under-delivers here: the wave stalls on fluctuations

* `verbose=2` profile of a stalled paper-scale run (k=5, w=0.05, 10d; `diag_r10.log`): the right-hand
  front advanced about 6 windows and the left-hand front about 1 window, then both stopped. The decoded part
  is clean (0 errors per bin) and the undecoded part is all-zero (wrong = true count per bin). The
  fronts are sharp, and BP sits at a fixed point (unsat ≈ 18000, unchanged for 300+ iterations).
  `diag_r10.log` was written by `runs/diag1.sh`, which runs `bsim n=1010000 d=10000 matrix=sc k=5 wfrac=0.05
  ratio=10 trials=1 threads=1 seed=1 iters=4000 lazy=1 giveup=300 verbose=2` (result: 0/1, 523
  iterations, 6385 wrong, cost 1.2364x LB).
* The two fronts stopped at different, random places. That points to local fluctuations: a window
  holds about d·w true elements (500 at paper scale with w = 0.05, so ±4.5%), and near threshold one denser
  window is enough to stop the wave. Both fronts must pass every window, so the needed margin is
  roughly the largest fluctuation over the chain (about 2σ ≈ 9%). That matches the observed gap between
  DE (≤ 9.5d) and simulation (10.25-10.5d) for k = 5.
* Rough scaling: total ≈ T_inf · (1 + boundary·w + c/sqrt(d·w)). Smaller w pays less boundary
  but has more fluctuation. At d = 1e4 the two terms balance near w ≈ 0.05, which is what the scan
  shows (w = 0.03 and w = 0.10 are both worse for k = 8). At small scale (d·w ≈ 100 per window) the
  fluctuation term dominates, and coupling barely beats uncoupled BP.
* Higher k helps at paper scale (lower MAP threshold: necessary bulk 8.23d for k = 8 vs 8.75d for k = 5), but
  k = 10 already did worse at 9.5d (0/2), and convergence is slower.

## 5. What failed (negative results)

* **Damping** (0.3/0.5/0.7, small; 0.5, paper; `damp1.jsonl`, not kept): no effect on the stall (0/4, 0/1).
* **BP-guided guessing with backtracking** (`dec1`-`dec4`, small k=5 w=0.1 10.5d). At a stall,
  the free variables next to unsatisfied checks with the smallest LLR are true 50-65% of the time
  (top 20-30 of ~45000; base rate 1.5%), so the ranking is informative. But no acceptance test
  could tell good guesses from bad: (i) a drop in unsatisfied checks, (ii) a gain in frozen
  variables (|LLR| ≥ 25), (iii) front movement (5th smallest/largest unsatisfied row). BP keeps
  oscillating near the front: unsatisfied ±30, frozen ±300, front ±50-100 rows, with no guess at all.
  Wrong guesses were accepted, and correct ones often did not move the front. Inconclusive to
  negative; it would need a quieter BP (e.g. freezing the far undecoded region) or a two-hypothesis
  comparison over many iterations. Not pursued further for lack of time.
* **GE / OSD finish on the residual** (diagnostic only, `dec2_small.log`, not kept). At a coupled stall
  (small, 10.5d), 671 true elements remain among 62708 unfrozen candidates touching 6929 residual
  rows; 133 of them rank outside the top 0.9·rows. The uncoupled control (11d) has 184 of 1000 outside. Same
  negative result as `../../theory/PROBE_NOTES.md`: a global GE finish is hopeless. A windowed GE at the front was
  not implemented.
* **Ring with a small gap** (`pring1.jsonl`, not kept; paper, k=5, gfrac = 0.3, w = 0.1/0.2, 9.6-10d): the seed never
  nucleates. BP converges within 31-59 iterations with only the bins next to the gap partly decoded.
  Reason: no variable lies entirely in the reduced-load plateau, because its window always reaches
  into full-load rows. The best-placed variable sees only ~25% average load reduction, while a variable
  at the end of an open chain sees ~50% (plus near-empty edge rows). Larger gaps at small scale (k=8, `ring1.jsonl`, not kept; seed 2): gfrac 0.6 with w=0.1 gives 8/8 at
  11.0d, vs 12/16 for the open chain. That is a small possible gain (it saves 0.4W ≈ 4% of rows) and is unconfirmed.
  **Seed rows** (a ring with no gap, plus 0.3d extra rows over the first W/2 positions, seedk 3): 2/8 at a total
  of 11.05d. Worse than the open chain. A ring with w=0.2 and gfrac 0.3 gives 0/8 at 11.25d, so a small gap also fails at small scale.

## 6. Practicalities

* **Unknown d** (`small3.jsonl`, script `small3.sh`, k=6 w=0.1 11.5d, 16 trials each): `dest=1` estimates d by solving
  Σ_i (1 − (1−2p)^{deg_i})/2 = #odd rows for p = d/n (Bob knows every row degree). Mean
  d̂ = 994 for d = 1000 and 16/16 decoded. With a wrong prior, dscale 0.8/0.9/1.1/1.25 gave 16/16
  in every case, with iteration counts 63-76 (vs 66). This was measured at a setting with margin (11.5d); sensitivity close to threshold
  was not measured. Expected estimator error: the odd fraction is binomial over l rows, so
  σ(d̂)/d ≈ 1-2% at paper scale, well inside the tolerated range.
* **Rateless extension** (not simulated): failure is local, since BP stalls at a dense spot and
  the rest of the chain decodes. So Alice should append rows that cover only the stalled region (its
  positions, which Bob sends back in about 2·17 bits), not uniform rows. One extra round plus a
  few hundred localized bits should rescue most near-threshold failures. That would let a
  two-round protocol run at about the DE threshold instead of the max-fluctuation threshold. Worth simulating:
  run at 9.5d (k = 8), and on a stall add `x` rows with window only over the stall's positions.

## 7. Repro

What is kept:

* Code: `bsim.cpp` (simulator), `de.cpp` (density evolution, modes `unc` and `sc`).
* Runners (in `runs/`): `build.sh` (builds `/tmp/cs/binary/bsim`, and the probe from `../../theory/modq_probe.cpp`), `pconf.sh`, `small2.sh`, `small3.sh`, `small4.sh`, `small5.sh`, `pkd.sh`, `de_unc.sh`, `de_sc.sh`, `diag1.sh`. `diag1.sh` also appends to `timing.jsonl` and writes `de_sc_N10k.log`, which are not kept.
* Results (in `runs/`): `pconf.jsonl` (paper headline), `small2.jsonl`, `small3.jsonl`, `small4.jsonl`, `small5.jsonl` (small scale), `pkd.jsonl` (paper scale, irregular mix), `de_unc.jsonl`, `de_sc.jsonl` (DE, run with `de.cpp`; each line carries its options), `diag_r10.log` (the stalled-run profile of §4).
* Tools: none; each jsonl line is one setting and can be read directly.

Development runs, logs and duplicates (the scans, the speed tests, the reproduction check and the table printer) were removed on 2026-11-23; their outcomes are in the text.

All scripts run inside WSL, find the study folder from their own location and rebuild `/tmp/cs/binary/bsim` if needed. From inside `runs/`:

```
bash pconf.sh 777 8 0.05 10 8      # paper headline (8 trials, fresh seed)
bash pconf.sh 777 8 0.05 9.75 8    # nearest setting below it
bash small2.sh 777 "8" "11.25 11"  # small k=8 w=0.1, 16 trials
bash small4.sh                     # irregular column weights (tuning, seed 2)
```
From Windows: `MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu -- bash /mnt/c/.../limit_study/oneway/archive/binary/runs/pconf.sh 777 8 0.05 10 8`.
Direct: `/tmp/cs/binary/bsim n=1010000 d=10000 matrix=sc k=8 wfrac=0.05 ratio=10 trials=8 threads=1
seed=777 iters=8000 lazy=1 giveup=400`.
Seeds: trial i uses `seed*1000003 + i*7919 + 12345` (as in the probe).

## 8. Best open ideas

1. A localized rateless top-up (§6). It attacks the actual failure mode, which is local stalls.
2. Irregular column weights at paper scale. kdist 3:0.3,8:0.7 decoded 2/2 at 9.75d and 1/2 at 9.5d (seed 1; `runs/pkd.jsonl`, see Headline).
   The small-scale gain (11.25d confirmed vs k=8 failing 2/16 there) suggests it is the best
   candidate for an 8/8 at 9.75d (1.206x). Next: run 8 trials on seed 777 at 9.75 and 9.5, and
   tune the degree mix.
3. Fewer fluctuations without more boundary cost: an open chain with a wider window only near the
   ends, or a chain whose window grows along it.
4. A windowed GF(2) elimination at the front, using BP's front ranking (top candidates 50-65% true)
   plus all rows within W of the front. This exploits the band structure and was not implemented.
5. A quieter BP for guessing: freeze the far undecoded region (fix the messages of variables more than
   2W beyond the front) so that front metrics are not dominated by oscillation noise.
