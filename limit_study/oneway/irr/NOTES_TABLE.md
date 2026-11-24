# One-way: a table of codes for every difference rate

*Layout (2026-11-23): code and notes are in this folder (`oneway/irr/`), scripts and result files in `runs/`, and the design records of the table (`tab_*.jsonl`, `tab_eval_*.jsonl`, `tab_*.sh`) in `runs/table/` (guide: `runs/INDEX.md`). Commands are run from inside `runs/` with the tools called as `python ../<tool>.py`; the table tools are run from inside `runs/table/` as `python ../../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

Written 2026-11-19 (evening), after `NOTES_2026-11-19.md`. That note ended with: the new codes are tuned to
one difference rate each, and only five rates have a code. This note is the fix: a table of codes for every
rate from "half of the larger set is different" to one difference in 9,635, a rule that picks the code from
the two set sizes alone, and simulations at rates between the table entries and at the paper's own one-way
test points.

Everything here is simulator-level (`osim.cpp`), like the rest of the one-way work.

**Later (2026-11-20): `NOTES_ERASURE.md`.** The failed runs of section 7 that the cycle finish did not settle
were looked at one by one. They are chains of weight-2 columns closed by weight-3 columns, not "heavier
columns" as section 7 says. A new finishing step settles all of them at dense rates, and with half of B
different it decodes without BP at 1.005x of the limit (1,000,000 differences). Sparse rates are unchanged.

## Summary

- **Table.** `mix_table.txt` holds 48 column-weight mixes, for n/d = 2 and n/d = 101 * 1.2^k, k = -21..25
  (n = |B|, d = number of differences; steps of 20 %). Design values (cost / limit at unlimited size,
  density evolution): 1.004 to 1.012, 1.009 on average.
- **Rule.** `pick_mix.py` returns the mix for any n and d: it interpolates the two neighbouring table mixes
  linearly in ln(n/d). It is a pure function of |A| and |B|, which both sides know. Checked by density
  evolution in the middle of all 47 steps: the interpolated mix is within 0.3 % of the tuned value every
  time. Taking the next table entry without interpolating loses up to 2.5 %.
- **Between table rates, 10,000 differences** (section 5): 9 rates from n/d = 2 to 396. At 1.06x of the
  limit 66 of 68 runs were exact, at 1.045x 65 of 68 (the tuned rate n/d = 101 had 35 of 36 at 1.045x).
  Four of the seven misses over all ratios were at one rate, n/d = 2.4, where fresh seeds then gave 48 of 48.
- **At the paper's one-way points** (1,000,000 common elements, 10,000 to 2,500,000 differences,
  section 6): all eight are exact in every run at 1.045x of the limit (1.058x for the first), and six of
  them at 1.02-1.03x; 4 to 6 runs per point, 36 for the first (eight more per point at 1.02x in
  section 10, where the 100,000-difference point lost 2 of 16; section 11 settles those two). The
  2,000,000-difference point needs the new
  finishing step of section 7 for that, the 2,500,000 one needs it at 1.03x. The paper's CommonSense is at
  2.3x to 4.6x of the limit on the same points.
- **More than half of B different** (the paper's three largest points): Bob decodes the common elements
  instead of the differences. Same sketch, and the cost bound log2 C(|B|, d) is symmetric in d and |B| - d.
- **Half of B different** is erasure decoding; the right code there is soliton-shaped and very different
  from the others (3 differences per row instead of 1.2). Started from the textbook soliton the design value
  is 1.0045; the lineage carried down from sparser rates was stuck at 1.06.
- **Three faults in the design tool were found and fixed on the way** (section 3). None produced a wrong
  design; two made results pessimistic, most of all at sparse rates.
- **A finishing step for one kind of failure** (section 7, simulator option `cyc=1`): when every row is
  satisfied and the set is still wrong, the error is often a cycle of weight-2 columns. Searching the cycle
  space of those columns rescued 4 of the 5 missed runs at the paper's dense points, and 2 of 7 on small dense
  instances (the other five are wrong sets that involve heavier columns).
- What is left: failed runs are detected and cost a second message (about 1 in 20-30 at 10,000
  differences; section 11 has what a second message does for four of them, `NOTES_2026-11-23.md` the
  second message in its final form); no rate above 9,635; small difference counts (hundreds) remain a
  finite-size problem that no table solves (measured in `NOTES_2026-11-23.md`, section 2).
- **Added 2026-11-23** (sections 9 to 11): real keys at 1.03x (16 of 16) and 1.02x (13 of 16); eight
  more runs at each large point (32 at 100,000 differences); the first point with the one finishing step
  (35 of 36, as before); a
  lookup for closed chains that makes the 100,000-difference point exact in all 38 runs at 1.02x; the
  second message measured; coupling on top of the final sketch (0 of 8 at 1.045x against 8 of 8 without).

## 1. The table

`python ../../tab_build.py show` (from `runs/table/`) lists every design run; `mix_table.txt` keeps the cheapest per rate. Columns of
the excerpt: n/d, design value, differences per row (average column weight * d / rows), average and largest
column weight.

| n/d | design value | differences per row | average weight | largest weight |
|---|---|---|---|---|
| 2.00 | 1.0045 | 3.12 | 6.3 | 200 |
| 2.63 | 1.0046 | 2.42 | 6.1 | 150 |
| 3.16 | 1.0049 | 2.15 | 6.2 | 150 |
| 4.55 | 1.0066 | 1.77 | 6.2 | 150 |
| 6.56 | 1.0075 | 1.56 | 6.4 | 150 |
| 9.44 | 1.0092 | 1.43 | 6.7 | 150 |
| 13.6 | 1.0115 | 1.33 | 6.9 | 150 |
| 23.5 | 1.0117 | 1.20 | 7.2 | 100 |
| 48.7 | 1.0101 | 1.20 | 8.5 | 150 |
| 101 (mix P2 of the earlier note) | 1.0089 | 1.20 | 9.8 | 150 |
| 209 | 1.0100 | 1.16 | 10.7 | 150 |
| 434 | 1.0089 | 1.19 | 12.2 | 200 |
| 901 | 1.0081 | 1.19 | 13.5 | 300 |
| 1,867 | 1.0068 | 1.24 | 15.4 | 300 |
| 3,872 | 1.0077 | 1.24 | 16.6 | 300 |
| 9,635 | 1.0079 | 1.21 | 17.9 | 300 |

By range: n/d 2-3.2: 1.0043-1.0049; 3.2-11: 1.0057-1.0095; 11-101: 1.0089-1.0117; 101-1,001: 1.0081-1.0114;
above: 1.0068-1.0091.

Two regularities came out of it:
- The best row density is not constant. It is 1.2 differences per row from n/d = 20 upwards and rises to
  3.1 at n/d = 2. Carrying a design from sparse to dense at a fixed density is what made the dense end
  look bad at first (1.011 at n/d = 9.4 but 1.042 at 3.2 with 1.33 differences per row).
- The share of weight-2 columns follows its stability limit, proportional to sqrt(p / (1 - p)) * (average
  weight) / (differences per row) with p = d/n: 0.49 at n/d = 2, 0.38 at 11, 0.20 at 101, 0.09 at 901,
  0.04 at 9,635.

## 2. How it was designed

Tool: `mk_table.py` (drives the LP of `de_lp.py`), `tloop.py`, `tpass.py`; results in `runs/table/tab_*.jsonl`
(the progress logs tab_*.log are not kept; every result line of them is in the matching jsonl file).

Names of the design results in `runs/table/` (`tab_<name>.jsonl`, read by `tab_build.py`): A1, A2, B1, B2, C,
D, E, U = chains started by `tab_run.sh`; F = `tab_F.sh`; G = LP from the textbook mix at n/d = 2 (1.060);
S = `tab_S.sh` (soliton end point); S-15 to S-20 = `tab_Sfar.sh`, `tab_Sfar2.sh`; T-9 to T-19 = `tpass.py tag=T`
(second pass, grow 1.12, heavy 70); L-13 to L-20 = `tloop.py k=<k>`; V-9, V-10 = the second pass at k = -9, -10
again after the early-stop fix (T-9, T-10, L-13 and L-14 are the four runs that stopped at 1.06-1.08). After
the fix in section 3, item 3, chains A1, A2, B1, B2, C, D, E and U were restarted at their third rate from the
design reached so far, and F from its start; `tab_run.sh` is the first start only.

- **Chains.** A mix designed for one rate still decodes at a denser rate (at a small loss) and breaks at a
  sparser one. So a chain walks from sparse to dense: each rate starts from the previous design at the same
  number of rows per difference and is improved by the LP. Chains C, D, E, B1, B2 cover n/d = 3.2 to 901;
  four start from designs of the earlier note (P2 at 101, and those at 21, 13 and 1001), B2 (n/d = 302
  down to 121) from a hand-made mix.
- **Sparse end, n/d > 1001.** A chain walking the other way (U): at every step the weight-2 share is cut
  to its new stability limit and the average weight raised by 5.5 %, then the LP. It gave 1.007-1.009 with
  1.2 differences per row. Two chains from hand-made starts (A1, A2) ended at 1.012-1.016 with only 1.0-1.1
  differences per row and were discarded.
- **Dense end, n/d < 20.** A second pass that makes the rows denser (average weight +12 %, redesign, repeat
  while it gains more than 0.08 %) brought n/d = 4.6-13.6 from 1.011-1.023 to 1.007-1.012.
- **End point n/d = 2** (p = 1/2: no prior information, BP is erasure decoding, the setting of LT codes
  and of coded random access). Start: the soliton weights 1/(i(i-1)), i = 2..300, put on the weights the LP
  may use, weight 2 cut by 4 %. That decodes at 1.013 and the LP brought it to 1.0045. The same design
  carried to n/d = 2.2-5.5 gave 1.004-1.008 there. Before that, the chain coming down from sparser rates
  had reached only 1.061 at n/d = 2.2, and an LP run started from the textbook mix below stayed at 1.060 at
  n/d = 2: both were stuck in the wrong shape, with half as many differences per row.
- **Check of the tool at p = 1/2**: the textbook mix 0.5 x^2 + 0.28 x^3 + 0.22 x^8 has its threshold at
  1/0.938 = 1.066 of the limit. `de_lp.py` gives 1.0655; the simulator fails at 1.04 (0 of 3) and decodes at
  1.10 (3 of 3) (`smoke50.jsonl`).

## 3. Faults found in the design tool

1. **Probability mass not kept at 1** (`de_lp.py`, `check_update`). The row update turns a mass of 1 + eps
   into exp(c * eps), c = elements per row, and the column powers raise that to the column weight. With c
   in the hundreds or thousands a round-off of 1e-13 grew to an overflow within a few iterations, once no
   mass was left at LLR 0, i.e. exactly when decoding was succeeding. The run then counted as "does not
   decode". Fixed by normalising. Consequence for earlier numbers: thresholds could only be too high, never
   too low. Re-measured: P2 at n/d = 101 is 1.0089 (was quoted as 1.011; re-measurement in `runs/table/tab_p2.out`,
   and the same value is the P2 line at n/d = 101 of `thr_grid.out`); the wide-margin mix R70 used at
   n/d = 141 / 201 / 283 is 1.053 / 1.105 / 1.163 (was 1.067 / 1.21 / 1.27; `thr_grid2_fixed.out`).
2. **LP solver** (`de_lp.py`, `simplex`): Bland's rule with an absolute pivot tolerance. With a small trust
   region it pivoted on tiny elements and returned points far outside the trust region (a "mix" of a
   single weight), or stopped with "unbounded". Such steps were rejected by the density-evolution check, so
   no wrong design came of it, but runs lost steps and some stopped early. Replaced by a version with
   relative pivot tolerances and a check of the result (old and new agree to four digits
   on a normal step).
3. **Early stop in my own new driver** (`mk_table.py`): three failed LP steps ended a run, also at its very
   start. Four redesign runs ended before they had moved (they show as 1.06-1.08 in `tab_build.py show`);
   fixed and redone the same evening.

## 4. Between the table rates: design values

`tab_eval.py`, `tab_eval_summ.py` (run from `runs/table/`; results `tab_eval_0.jsonl` to `tab_eval_3.jsonl`). For each of the 47 steps between neighbouring table rates, two mixes
were tested by density evolution at fixed margins above the tuned value (+0.3, +0.6, +1.2, +2.5, +5 %):

| rule | where | result |
|---|---|---|
| interpolate the two neighbours | middle of the step | decodes within +0.3 % in all 47 steps |
| take the sparser neighbour as it is | at the denser neighbour's rate (its worst place) | within +2.5 % in 43 steps (not within +1.2 %); within +0.3 to +1.2 % in the 4 densest steps |

So the rule is interpolation. (Interpolating two designs five times apart had failed in the earlier note;
neighbours 20 % apart that come from the same chain are close enough.)

## 5. Between the table rates: simulation

One message, no top-up, interpolated mix, 10,000 differences unless noted; rates in the middle between two
table entries. "cost / limit" counts all bits sent (rows + 96 bits for |A| and the check). Files
`offgrid.jsonl`, `offgrid3.jsonl`, `dg24.jsonl`; `python ../summ.py <file>` prints them.

| n/d | \|B\| | exact runs at about 1.08x | 1.06x | 1.045x |
|---|---|---|---|---|
| 2.0 (table end) | 20,000 | 8 of 8 | 8 of 8 | 8 of 8 |
| 2.4 | 24,000 | 7 of 8 | 6 of 8; fresh seeds 48 of 48 | 7 of 8 |
| 3.0 | 30,000 | 8 of 8 | 8 of 8 | 8 of 8 |
| 5.0 | 50,000 | 8 of 8 | 8 of 8 | 8 of 8 |
| 12.4 | 124,000 | 8 of 8 | 8 of 8 | 8 of 8 |
| 30.9 | 309,000 | 8 of 8 | 8 of 8 | 7 of 8 |
| 64.0 | 640,000 | 8 of 8 | 8 of 8 | 7 of 8 |
| 159 | 1,593,000 | 8 of 8 | 8 of 8 | 8 of 8 |
| 396 | 3,964,000 | 3 of 4 | 4 of 4 | 4 of 4 |
| 987 (5,000 differences) | 4,932,500 | 4 of 4 (and 4 of 4 at 1.10x) | 4 of 4 | not run |
| 2,455 (3,000 differences) | 7,364,000 | not run: four parallel runs need 12 GB in this simulator; stopped to keep memory for section 6 | | |

(From n/d = 159 up BP is damped, `damp=0.5`, as in all earlier sparse runs. The 2.4 line: 4 of the first 24
runs failed; two fresh batches of 24 at 1.064x, one with each rule, were all exact, and the two table
rates around it gave 23 of 24 and 22 of 24, so this is the general failure rate of small dense instances
and not an effect of interpolating. With 100,000 differences n/d = 2.4 gave 8 of 8 at 1.06x and at 1.045x.)

Compared with the tuned rate (n/d = 101, mix P2: 36 of 36 at 1.058x, 35 of 36 at 1.045x), rates between
table entries behave the same.

## 6. The paper's own one-way test points

Paper, section 7.2 and Figure 2(a): |A| = 1,000,000 is fixed, A is a subset of B, and |B \ A| takes eight
values from 10,000 to 2,500,000. So the paper's one-way points lie between n/d = 101 and n/d = 1.4, the
dense half of the table. Its CommonSense costs below are read off the figure by eye (about +-0.02 MB),
except the first, which the text gives.

From 1,500,000 differences on, more than half of B is different. Bob then decodes which of his elements
ARE in A (1,000,000 among |B|): he complements the received syndrome with the syndrome of his whole set.
The simulator is given n = |B| and 1,000,000 ones to find, which is the same decoding problem.

Final table, interpolated mix, one message (`paper8f.jsonl`, `paper8h.jsonl`; the first line is
`h1p.jsonl`, `h2p.jsonl` and `h3p.jsonl`). "With the cycle finish" repeats the batches that had a miss with the finishing step of
section 7 switched on (`cyc_big.jsonl`, same seeds).

| differences | \|B\| | n/d used | limit | CommonSense in the paper | exact runs, by cost / limit | with the cycle finish | our cost |
|---|---|---|---|---|---|---|---|
| 10,000 | 1,010,000 | 101 | 10.12 KB | 22.9 KB (2.26x) | 1.058x: 36 of 36; 1.045x: 35 of 36 | not run | 10.6 KB at 1.045x |
| 100,000 | 1,100,000 | 11 | 60.43 KB | about 150 KB (2.5x) | 1.045x, 1.03x, 1.02x: 6 of 6 each | - | 61.6 KB at 1.02x |
| 200,000 | 1,200,000 | 6 | 97.50 KB | about 250 KB (2.6x) | 1.045x, 1.03x, 1.02x: 6 of 6 each | - | 99.5 KB at 1.02x |
| 500,000 | 1,500,000 | 3 | 172.2 KB | about 510 KB (3.0x) | 1.045x: 4 of 4; 1.03x: 2 of 4 | 1.03x: 3 of 4 | 179.9 KB at 1.045x |
| 1,000,000 | 2,000,000 | 2 | 250.0 KB | about 820 KB (3.3x) | 1.06x, 1.045x, 1.03x: 4 of 4 each | - | 257.5 KB at 1.03x |
| 1,500,000 | 2,500,000 | 2.5 | 303.4 KB | about 1.13 MB (3.7x) | 1.045x, 1.03x: 4 of 4 each | - | 312.5 KB at 1.03x |
| 2,000,000 | 3,000,000 | 3 | 344.4 KB | about 1.45 MB (4.2x) | 1.045x: 3 of 4; 1.03x: 3 of 4 | 1.045x: 4 of 4; 1.03x: 4 of 4 | 354.7 KB at 1.03x |
| 2,500,000 | 3,500,000 | 3.5 | 377.6 KB | about 1.74 MB (4.6x) | 1.045x: 4 of 4; 1.03x: 3 of 4 | 1.03x: 4 of 4 | 388.9 KB at 1.03x |

So the sketch costs 2.2 to 4.5 times less than the paper's CommonSense on its own points, at 1.02x to 1.045x
of the limit. 1.02x was the lowest ratio tried at 100,000 and 200,000 differences, so the edge was not
located there.
The paper notes that its protocol falls behind Graphene (about 1.5 MB) above 2,000,000 differences; that
is the region where decoding the common elements keeps the cost near the bound.

An earlier state of the table (the two entries around n/d = 11 and 6 before the denser second pass;
its result file paper8.jsonl is not kept, these counts are its record) gave 4 of 4 at 1.06x, 1.045x and 1.03x for 100,000 differences, and 3 of 4, 4 of 4, 4 of 4
for 200,000.

Runs are slow: one BP run took 2 to 11 minutes on one core of a busy machine for |B| = 1.1 to 3.5 million.
Nothing in the simulator is optimised for speed, and the paper's decoding time was not compared.

## 7. What a failed run looks like

Every failure is detected (64-bit check, or the number of decided differences is not d) and costs a second
message; none is a silent wrong answer. Two kinds were seen:

- **BP stalls** with most differences undecided: n/d = 30.9 and 64 at 1.045x, once each. Same thing as at
  n/d = 101; goes away with size or 1.5 % more rows.
- **A small wrong set** (2 to 90 elements) with zero to a few unsatisfied rows, which the finishing steps
  did not settle: 500,000 differences at 1.03x (two runs: 2 and 6 wrong elements), 200,000 differences
  with the earlier entries (5 wrong), n/d = 396 (16 wrong), and the small dense instances of section 5.
  The same kind caused all three misses at 100,000 differences, n/d = 101, in `h2L.jsonl` (two with mix
  P2, one with P1). These come from
  the weight-2 columns: two of them on the same pair of rows ("twins"; about 0.25 such pairs are expected
  at 500,000 differences), or a longer cycle of them. Flipping a whole cycle leaves every row satisfied, and
  BP is confident in the side of the cycle with fewer ones, so the existing finishing steps, which work from
  uncertain elements, do not see it. The rate does not fall with more rows, and it is highest around
  n/d = 3, where the weight-2 columns are many and both sides of a cycle are nearly equally likely.

### The cycle finish (added 2026-11-20, `cyc=1`)

`cyc_finish` in `osim.cpp` (off by default). It runs when BP has ended with every row satisfied, or with exactly two unsatisfied,
and the set is wrong (its size is not d, or the 64-bit check fails):

1. Weight-2 columns are edges between their two rows. With two unsatisfied rows, flip the shortest chain of
   such edges that joins them; both rows are then satisfied.
2. Take the 2-core of that graph (all cycles lie in it; it had 0 to 20,000 edges in these runs), a cycle
   basis of it, and try every combination of basis cycles (at most 2^22; the shortest 22 if there are more).
   The size of the set and the 64-bit check choose. In the simulator "the check agrees" is "no wrong element
   is left"; with 2^22 candidates a 64-bit check leaves a false accept at 2^-42.

No extra communication. Same seeds as the batches it is compared with:

| batch | without | with the cycle finish |
|---|---|---|
| 500,000 differences, 1.03x | 2 of 4 | 3 of 4 (the twin; the other miss has 2 unsatisfied rows and 6 wrong elements). Run again on 2026-11-20 with the same seed: 4 of 4, the other miss is settled by the chain between its two unsatisfied rows; see `NOTES_ERASURE.md`, section 1 |
| 2,000,000 differences, 1.045x | 3 of 4 | 4 of 4 |
| 2,000,000 differences, 1.03x | 3 of 4 | 4 of 4 |
| 2,500,000 differences, 1.03x | 3 of 4 | 4 of 4 (chain between the two unsatisfied rows) |
| n/d = 2.195, 10,000 differences, 1.064x | 23 of 24 | 24 of 24 |
| n/d = 2.634, 10,000 differences, 1.064x | 22 of 24 | 23 of 24 |
| n/d = 2.4, 10,000 differences, the batch with 4 misses of 24 | 20 of 24 | 20 of 24: those wrong sets (15 to 190 elements) are not cycles of weight-2 columns (in one of the runs the weight-2 graph had no cycle at all). They are chains of weight-2 columns closed by weight-3 columns; the erasure finish settles all four (`NOTES_ERASURE.md`) |
| n/d = 2 and 3, 10,000 differences, 1.06x and 1.045x (new seeds) | not run | 24 of 24 in all four batches |

(`cyc_test.jsonl`, `cyc_big.jsonl`; `python ../cyc_summ.py <file>`.) It also takes over cases that the slower
elimination finish used to settle. What it does not cover: wrong sets that involve columns of weight 3
(written here first as "heavier columns"; it is weight 3 in every case looked at since), and more than two
unsatisfied rows. The erasure finish of `NOTES_ERASURE.md` covers both at dense rates. The three misses of mix P2 and P1 at 100,000 differences, n/d = 101 (5, 5 and 10
wrong elements) were not rerun with it (each batch is an hour at |B| = 10.1 million).

## 8. Limits

- Runs per line: 4 to 8, at most 48. Good enough to say "works at this ratio", not to give failure rates
  below a few percent. The paper's large points have 12 to 22 runs each since section 10.
- 10,000 differences or more, except the two sparsest lines (5,000 and 3,000). With hundreds of
  differences the loss is finite size and no table changes it (earlier: 1.20x at 1,000 differences,
  n/d = 1001).
- n/d above 9,635 is refused by `pick_mix.py`. Extending the table means continuing chain U.
- One-way, one-bit sketch only. The two-way protocols use other mixes and estimate the rate; nothing here
  was applied to them.
- Real keys: 16 runs at each of two ratios (section 9). Positions are seeded hashes of the keys, so
  nothing depends on the keys except through collisions of the 64-bit hash.

## 9. Real keys (2026-11-23)

The simulator reads real keys with `keys=<part file>` and `keys_side=a|b`. A part file comes from the
split of an Ethereum snapshot pair (`../../twoway/fpdf/eth_split.cpp`, started by
`../../twoway/fpdf/runs/eth_go_50d.sh`) and holds the 64-bit ids of the entries both snapshots share, of
those only in the first snapshot and of those only in the second. B is one snapshot's entries in the part
and A is the shared ones, so A is a subset of B and Bob has to find that snapshot's own entries. With
keys, an element's weight and rows come from a hash of its id and the seed (its own splitmix stream)
instead of the one random stream of the generated instances; which elements are missing is then the same
in every run.

Parts 0 to 7 of the fifty-day pair (snapshots 22020359 and 22399992), the mix looked up by `pick_mix.py`
(rule interp), 1.03 times the limit, `one=1`, one run per part (`runs/real2.sh`, which calls
`runs/real1.sh`; results `runs/real_keys.jsonl`):

| B | entries | to find | n/d | exact | by BP alone | KB per part (limit) | seconds |
|---|---|---|---|---|---|---|---|
| the newer snapshot's part | 2.28M | 131,657 to 132,661 | 17 | 8/8 | 8 | 93.7 (91.0) | 203 to 329 |
| the older snapshot's part | 2.19M to 2.20M | 43,579 to 44,241 | 50 | 8/8 | 4, the other 4 by the finishing step | 40.1 (38.9) | 224 to 636 |

Both rates lie between table entries, so the mixes are interpolated ones at sizes nothing was tuned for.
The times were taken while the two-way run used every core.

The same 16 runs at 1.02 times the limit (`runs/real3.sh`, appended to `runs/real_keys.jsonl`):

| B | to find | n/d | exact at 1.02 | by BP alone | KB per part (limit) | what the failed runs were |
|---|---|---|---|---|---|---|
| the newer snapshot's part | about 132,000 | 17 | 7/8 | 4 | 92.8 (91.0) | BP ends with 3 rows unsatisfied and 33 elements wrong |
| the older snapshot's part | about 44,000 | 50 | 6/8 | 5 | 39.7 (38.9) | BP does not get going in two runs (over 100,000 rows unsatisfied) |

So on real keys 1.03 is the ratio without a failure (16 of 16) and 1.02 is past the edge (13 of 16), most
clearly at 44,000 differences. This is in line with the generated instances, where 1.02 holds from 200,000
differences up and is at the edge at 100,000 (section 10). There is no generated run at 44,000 differences
to compare with.

## 10. More runs at the paper's large points (2026-11-23)

The points of the report's table from 100,000 differences up rested on 4 to 6 runs each. Eight more per
point on fresh seeds, at the table's ratio 1.02 and with the method as the report describes it (`one=1`;
the earlier runs used the older chain of steps). |A| = 1,000,000 throughout; from 1,500,000 differences
on Bob decodes the common elements. `runs/more1.sh`, `runs/more2.sh` → `runs/paper_more.jsonl`.

| differences | \|B\| | new runs at 1.02 | by BP alone | earlier runs at 1.02 | together |
|---|---|---|---|---|---|
| 100,000 | 1,100,000 | 6/8 (seed 301), 8/8 (seed 311) | 5, 7 | 6/6 | 20/22 |
| 200,000 | 1,200,000 | 8/8 | 6 | 6/6 | 14/14 |
| 500,000 | 1,500,000 | 8/8 | 5 | 4/4 | 12/12 |
| 1,500,000 | 2,500,000 | 8/8 | 5 | 4/4 | 12/12 |
| 2,000,000 | 3,000,000 | 8/8 | 7 | 4/4 | 12/12 |
| 2,500,000 | 3,500,000 | 8/8 | 6 | 4/4 | 12/12 |

Five points hold on the fresh seeds. At 100,000 differences (n/d = 11) two of the first eight runs
failed at 1.02, one of them with every row satisfied and the set wrong; both are caught by the set size
and the check. The second seed gave 8 of 8 at 1.02 and 8 of 8 at 1.03. So 1.02 is at the edge for this
point, about one failed run in ten, and 1.03 is the ratio without a failure so far (14 of 14 with the
six earlier runs). The 1,000,000-difference point (exact solving without BP, 14 of 14 at 1.005) was not
run again. A run took 2 to 7 minutes.

Later the same day the two failed runs were looked at (`NOTES_ERASURE.md` section 10). Both are a triangle
of two-row elements, and the finishing step now has a lookup for such closed chains (`ef_cw=1`). With it
both runs are exact; section 11 has the count on a fresh seed.

## 11. Loose ends of the one-way method, closed on 2026-11-23

**The first point with the method as described.** The 1.045x at 10,000 differences was measured with the
older chain of finishing steps. The same 36 runs with `one=1` (`runs/one2.sh`, `runs/one_10k.jsonl`): 35
of 36 exact, 27 by BP alone, the same single run failing (BP does not get going).

**Closed chains at 100,000 differences** (`runs/cw1.sh`, `runs/cw_fix.jsonl`, `one=1 ef_cw=1`, 1.02x):
the two failed runs of section 10 are exact, and so are 16 of 16 on a fresh seed (14 by BP alone, two by the
finishing step, one of those through a closed chain). All 38 runs made at this point at 1.02x are exact
once the lookup is on; the 20 that were exact before did not need it.

**The second message.** A failed run is detected by the set size and the check, and Bob asks for more. The
fallback in the simulator is `topup=0.01`: Alice sends 1 % more rows of the same sketch (each element joins
the new rows in proportion to the rows it already has), BP goes on from where it was, and the finishing
step runs again; up to three times. Four failed runs were repeated with it (`runs/top1.sh`,
`runs/top_up.jsonl`; `skip=<t>` repeats run t of the original batch, so the first message is the same):

| failed run | what was wrong after the first message | second message | cost / limit in the end |
|---|---|---|---|
| 10,000 differences, 1.045x (seed 77, run 20) | BP did not get going, 35,000 rows unsatisfied | exact after 1 % more rows | 1.056 |
| n/d = 396, 10,000 differences, 1.08x (seed 95, run 3) | 1 row unsatisfied, 16 elements wrong | exact after 2 % more rows (two requests) | 1.103 |
| 100,000 differences, 1.02x (seed 301, run 1) | a triangle and one more element, 2 rows unsatisfied | not exact after 3 % more rows | (1.051 spent) |
| 100,000 differences, 1.02x (seed 301, run 7) | a triangle, every row satisfied | not exact after 3 % more rows | (1.051 spent) |

More rows of the same sketch help where BP was short of rows. They do not help against a triangle: its
three elements have two rows each, so each of them joins 1 % more rows with a probability of 2 %, and
almost always none of the new rows touches the triangle. That case is what the closed-chain lookup is for,
and it needs no second message. For the wrong sets that are neither (a few dozen elements, as in the one
failed real-key run at 1.02) there is now a second kind of second message, a check block in which every
element takes one row. With both kinds, nine failed runs were repeated and all are exact, none with more
than one request (`NOTES_2026-11-23.md`, section 1).

**Spatial coupling on top of the final sketch** (`runs/sc1.sh`, `runs/sc_on_irr.jsonl`). The paper's first
point with the table's mix, the same seed in every line, eight runs a line, `one=1`, BP allowed 3,000
iterations. "Coupled" is the first study's construction: every element's rows lie inside a window of 5 %
of the sketch (`matrix=sc wfrac=0.05`).

| rows per missing element | cost / limit | rows anywhere (the method) | coupled, 5 % window |
|---|---|---|---|
| 8.30 | 1.027 | 4/8 | 0/8 |
| 8.45 | 1.045 | 8/8 | 0/8 |
| 8.90 | 1.101 | not run (8/8 already at 8.45) | 1/8 |

The first two lines could not have come out otherwise. In a coupled sketch the elements sit at positions
0 to 95 % of the length and reach 5 % further, so the middle rows are loaded as if the sketch had only
95 % of its rows. At 8.45 rows that is 8.03 per missing element, below the 8.09 bits that the limit itself
asks for, so the middle cannot be decoded by any decoder; BP stops with about 24,000 rows unsatisfied in
every run. The window costs its own width in rows, 5 %, and the final sketch has only 4.5 % left above the
limit. The third line gives the coupled sketch those 5 % back (8.90 x 0.95 = 8.45): one run of eight is
exact, and six of the other seven end with 33 to 513 rows unsatisfied, which is the stalled wave of
`../archive/binary/NOTES.md` section 4 again. The mix was designed for rows anywhere and nothing was
re-tuned for the coupled sketch, so this is not the best a coupled one-bit sketch can do (that is the
1.24x of `../archive/binary/`); it says that coupling cannot be added to the final sketch as it is.

## Files

- Code (this folder): `mix_table.txt` (the table), `pick_mix.py` (lookup and interpolation, pure python),
  `osim.cpp` (simulator; cycle finish under option `cyc=1`), `de_lp.py` (design tool, with the fixes of
  section 3), `mk_table.py`, `tpass.py`, `tloop.py` (design drivers).
- Runners (`runs/`): `bin.sh` (builds the simulator into the Linux home directory), `tq.sh` (simulation
  runner that looks the mix up).
- Design records (`runs/table/`): `tab_run.sh`, `tab_F.sh`, `tab_S.sh`, `tab_Sfar.sh`, `tab_Sfar2.sh`
  (scripts) and the 38 results `tab_<name>.jsonl` (names in section 2); off-grid design values
  `tab_eval_0.jsonl` to `tab_eval_3.jsonl`; `tab_p2.out` (P2 at n/d = 101 re-measured, 1.0089, section 3).
- Simulations (`runs/`): `p8c.sh`, `p8d.sh`, `p8e.sh`, `p8g.sh` + `paper8f.jsonl`, `p8h.sh` + `paper8h.jsonl`
  (section 6); `offgrid.sh`, `offgrid2.sh` + `offgrid.jsonl`, `offgrid3.sh` + `offgrid3.jsonl`, `dg24.sh` +
  `dg24.jsonl` (section 5); `real1.sh`, `real2.sh`, `real3.sh` + `real_keys.jsonl` (section 9); `more1.sh`,
  `more2.sh` + `paper_more.jsonl` (section 10); `one2.sh` + `one_10k.jsonl`, `cw1.sh` + `cw_fix.jsonl`,
  `top1.sh` + `top_up.jsonl`, `sc1.sh` + `sc_on_irr.jsonl` (section 11);
  `smoke50.sh` + `smoke50.jsonl` (check at p = 1/2); `cyc1.sh` + `cyc_test.jsonl`,
  `cyc2.sh`, `cyc3.sh` + `cyc_big.jsonl` (cycle finish).
- Tools (this folder): `tab_build.py`, `tab_eval.py`, `tab_eval_summ.py` (run from `runs/table/`),
  `summ.py`, `cyc_summ.py` (run from `runs/`); `thr_grid.py`, `thr_grid2.py` (run from `runs/`, print
  `runs/thr_grid.out` and `runs/thr_grid2_fixed.out`, section 3). Erasure finish: see `NOTES_ERASURE.md`.

Development runs, progress logs and duplicates (among them the first paper-point runs and the build checks of
the cycle finish) were removed on 2026-11-23; their outcomes are in the text above.
