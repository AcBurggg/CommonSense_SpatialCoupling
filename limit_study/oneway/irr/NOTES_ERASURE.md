# One-way: the erasure finish, and decoding without BP when half of B is different

*Layout (2026-11-23): code and notes are in this folder (`oneway/irr/`), scripts and result files in `runs/` (guide: `runs/INDEX.md`). Commands are run from inside `runs/`, with the tools of this folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

Written 2026-11-20, after `NOTES_TABLE.md`. That note ended with a kind of failed run that no finishing
step settled, and a guess about its cause ("wrong sets that involve heavier columns"). This note is what
those runs really were, a finishing step that settles them at dense rates, and what that step turned out
to be good for beyond finishing.

Everything is simulator-level (`osim.cpp`). n = |B|, d = the number of elements Bob has to find among
them, x = cost / limit with the 96 bits of the check and the size included.

## Summary

- **What the failed runs were.** Every one of them, dense or sparse, is made of columns of weight 2 and 3
  only: chains of weight-2 columns closed by two or three weight-3 columns (or by nothing: a plain cycle).
  BP is confident in most members, so no step that starts from uncertain elements can see them. My guess
  in `NOTES_TABLE.md` (heavier columns) was wrong.
- **The erasure finish** (`ef=1`, off by default). A class of columns is declared unknown whatever BP says
  about them, the rest keep BP's decision, and "every row satisfied" is solved exactly for the unknown
  ones: peeling, then inactivation decoding of what peeling leaves, then the set size and the 64-bit check
  choose among what is still free. Largest class first; the largest is "every column".
- **At dense rates (n/d = 2 to 3) it settles every recorded failure**: the n/d = 2.4 batches go from
  7, 6 and 7 of 8 to 8 of 8, n/d = 2.635 from 22 to 24 of 24. It needs milliseconds: the part that
  peeling cannot do had 13 to 24,000 columns and needed 1 to 23 inactivated columns.
- **It moves the working point at small sizes.** 10,000 differences, 24 runs per line, at least 23 exact:
  n/d = 2 at 1.017x (was 1.05x), 2.2 at 1.024x, 2.4 at 1.028x and 2.635 at 1.039x (were tested at
  1.064x), n/d = 3 unchanged at 1.049x.
- **Half of B different needs no BP at all.** There the prior says nothing and "every row satisfied" is a
  plain linear system. At the paper's 1,000,000-difference point (|B| = 2,000,000): exact in 8 of 8 runs at
  1.005x of the limit in 5 to about 20 seconds per run. BP was run at 1.03x before and takes about six
  minutes. Below 1.0045x the code itself stops determining the answer (5 of 5 runs at 1.003x left 187 to
  804 free columns).
- **The paper's other dense points** (500,000, 1,500,000, 2,000,000 and 2,500,000 differences): exact in 4
  of 4 runs each at 1.02x of the limit. 1.02x had not been tried there; of the 16 runs BP alone finished
  10, the cycle finish 4, the new step 1 and the flip search 1.
- **One finishing step is enough** (section 7, added later the same day). The four steps after BP (flip
  search, cycle finish, LLR-based elimination, erasure finish) were compared on identical BP results over
  561 runs. The erasure finish with a slightly longer ladder of unknown sets, run alone, is exact
  in 507 of them; all four steps together in 504; the chain before today in 415. Option
  `one=1`.
- **Sparse rates are not covered.** The same step fails there for a structural reason: the uncertain
  columns outnumber the rows they sit in, so solving exactly leaves thousands of free columns, and the
  prior, which the step ignores, is what would have to choose. The failed runs at n/d = 101 and 396
  (about 1 run in 12 to 36 at the working ratios) stay failed and cost a second message.
- **Added 2026-11-23.** The step's last rule that the simulator decided from the true answer is now
  carried out, through the 64-bit check, with the same results on 524 runs (section 9). The same device
  covers an error the one step turned out to miss, a closed chain of two or three two-row elements
  (`ef_cw=1`, section 10): it settles the two runs that had failed at 100,000 differences and was needed
  in one of 16 fresh ones.

## 1. What the failed runs were

Each recorded failure was run again alone with a printout of its wrong set (`dx1.sh`, `dx2.sh`, `dx5.sh`,
`tqv.sh`; option `verbose=1` now ends with the wrong elements grouped into connected pieces).

| run | unsatisfied rows | wrong elements | made of |
|---|---|---|---|
| n/d = 2.4, 10,000 differences, 1.084x | 0 | 15 | 13 of weight 2, 2 of weight 3; one piece |
| same, 1.064x | 0 | 30 | 28 of weight 2, 2 of weight 3; one piece |
| same, 1.064x | 1 | 40 | 37 of weight 2, 3 of weight 3; one piece |
| same, 1.049x (BP stalled) | 112 | 190 | weight 2, and 6 of weight 3; 48 pieces, one of 105 elements |
| n/d = 2.635, 1.064x | 7 | 89 | one piece of 81 of weight 2 and 5 of weight 3; three single uncertain elements |
| n/d = 396, 10,000 differences, 1.08x | 1 | 16 | 13 of weight 2, 3 of weight 3 |
| n/d = 101, 100,000 differences, mix P2 | 0 | 5 | five of weight 2 that form a cycle |
| n/d = 101, 100,000 differences, mix P1 | 1 | 10 | 9 of weight 2, 1 of weight 3 |
| n/d = 101, 10,000 differences, 1.039x, three runs | 1, 5, 33 | 7, 9, 56 | weight 2 and 3 only |

No wrong element has weight above 3 in any of them. In the pieces with all rows satisfied every row is
touched exactly twice: the piece is a codeword, a closed structure. Two weight-3 columns joined by three
chains of weight-2 columns is the commonest shape. BP is confident in most members: |LLR| 13 to 35 in most
of these runs (in one run most members sit at 7).

The 5-cycle at n/d = 101 is the clean example of why BP cannot do better: three of its five columns are
true differences, flipping the whole cycle leaves every row satisfied, and the two-ones side is 99 times
more likely a priori than the three-ones side. BP chose the likelier side. Only the set size (99,999
instead of 100,000) and the check show that it is wrong.

**Why dense rates have so many of them.** Take the weight-2 columns as edges between their two rows. The
number of such edges per row, times two, is the average degree c of that graph:

| n/d | 2.0 | 2.2 | 2.4 | 2.635 | 3.0 | 3.5 | 5 | 12.4 | 101 |
|---|---|---|---|---|---|---|---|---|---|
| c at 1.045x | 0.94 | 0.95 | 0.96 | 0.97 | 1.00 | 1.04 | 1.18 | 1.74 | 4.8 |

c = 1 is where chains in a random graph become arbitrarily long. The designs sit there because BP's
stability condition (weight-2 share times row weight, times a factor that is 1 at "half different") puts
them there; it is the same number. So at n/d = 2 to 3 the weight-2 columns form long chains, and a few
weight-3 columns close them into codewords of 15 to 90 elements. Above n/d = 3 the graph has a giant
component, but there the prior protects: a closed structure is a wrong answer only if the truth has more
ones on it than the alternative.

One correction to `NOTES_TABLE.md`, section 7: the run at 500,000 differences, 1.03x with 2 unsatisfied
rows and 6 wrong elements is listed there as not settled by the cycle finish. Run again twice with the
same seed it is settled by it (`dx2_a.out`, `ef_paper.jsonl`: 4 of 4). The recorded line reports a
weight-2 core of at most 640 columns for the batch, and this run alone has 1,297, so the recorded batch
never reached that part of the step. My reading is that it was run with a build from before the "two
unsatisfied rows" case was added; I did not find another explanation.

## 2. The step

`ef_finish` in `osim.cpp`. Options: `ef=1` runs it after
the other finishing steps, `ef=2` before them, `ef=3` instead of them. Off by default.

The unknowns are a set U of columns. Every other column keeps its BP decision. Then:

1. **Peel.** A row with exactly one unknown fixes it. Repeat. This is erasure decoding and costs one pass
   over the matrix. What is left, the core, has at least two unknowns in every row. A wrong set that lies
   in U and satisfies every row lies inside the core.
2. **Inactivation decoding of the core.** When no row has a single unknown, one column of a row with the
   fewest unknowns is set aside as a symbol and peeling goes on; every column peeled after that is a sum of
   such symbols. The rows left over at the end are a dense linear system in the set-aside columns only,
   solved by Gauss-Jordan. This is the decoder of Raptor codes. Its cost is set by the number of
   set-aside columns, not by the size of the core.
3. **Choose.** The solution is one particular answer plus any combination of the free columns that
   remain. With at most 22 free columns every combination is tried and the set size and the 64-bit check
   choose (2^22 candidates leave a false accept at 2^-42, as for the cycle finish). With more, the free
   columns are tried one at a time and the 22 least reliable in every combination, and the step is then
   not exhaustive.

U is tried from large to small: every column; then the columns of weight at most 30, 10, 6, 3, 2 together
with the columns whose |LLR| is below 40, 25, 15, 8; then the uncertain columns alone. A set whose system
has no solution, or whose candidates were all tried, rules out every smaller set, so in the usual case one
set is looked at. A set with more unknowns than rows by a margin is skipped without work.

It replaces the cycle finish in what it can do (the weight-2 class alone is the cycle finish, without the
limit of two unsatisfied rows) and it does not depend on BP's confidence in the unknown columns at all.

## 3. Results at dense rates

**The recorded failures.** All five small ones are solved at the first set, every column unknown, in at
most 0.02 s: cores of 13 to 24,202 columns, 1 to 23 columns set aside, 0 to 3 free (`dx3.sh`; it prints to the screen, so no result file is kept, and running it again gives these lines).

**The batches they came from, same seeds** (`ef_test.jsonl`; first version of the step, same results):

| batch | before | with the erasure finish |
|---|---|---|
| n/d = 2.4, 8 runs each at 1.084x, 1.064x, 1.049x | 7, 6, 7 | 8, 8, 8 |
| n/d = 2.195, 24 runs, 1.064x | 23 (24 with the cycle finish) | 24 |
| n/d = 2.635, 24 runs, 1.064x | 22 (23 with the cycle finish) | 24 |

**Lower ratios, 10,000 differences, 24 runs per cell** (`ef_low.jsonl`; BP, all steps, then `ef=1`):

| n/d | exact runs by cost / limit |
|---|---|
| 2.0 | 1.017x: 23; 1.013x: 20; 1.009x: 16; 1.005x: 0 |
| 2.195 | 1.024x: 24; 1.016x: 18; 1.010x: 0 |
| 2.4 | 1.034x: 24; 1.028x: 23; 1.022x: 8; 1.016x: 1 |
| 2.635 | 1.049x: 24; 1.039x: 24; 1.029x: 22; 1.019x: 1 |
| 3.0 | 1.049x: 24; 1.039x: 22; 1.029x: 19; 1.019x: 4 |

Before the step the same sizes had: n/d = 2 at 1.050x 24, at 1.035x 22, at 1.025x 19; n/d = 2.4 at 1.049x
22, at 1.034x 20; n/d = 3 at 1.049x 24, at 1.034x 22 (`ef_test.jsonl`, counting only the runs not finished
by the new step; other seeds, and BP was given 1,500 sweeps there against 600 here). The gain is at
n/d = 2 to 2.635 and nothing at 3. The runs that still fail are runs in which BP
never got going (thousands of unsatisfied rows): with fewer rows than columns the step needs BP's
decisions for the heavy columns, and there are none.

**The erasure finish alone after BP** (`ef=3`, `ef_only.jsonl`, same seeds as above): the same counts at
every ratio that works (24, 24, 24, 24, 24 at n/d = 2.195 to 3), and fewer at the marginal ones (22
against 23 at n/d = 2.4, 1.028x; 15 against 19 at n/d = 3, 1.029x). The LLR-based elimination still
settles some stalled runs that this step does not, so the steps stay in a chain.

**The paper's dense points** (1,000,000 common elements; 4 runs per cell; BP, all steps, `cyc=1 ef=1`;
`ef_paper.jsonl`, seeds of `paper8f.jsonl`):

<!-- PAPER_TABLE_BEGIN -->
| differences | limit | before (BP and the earlier steps) | BP, all steps and the erasure finish | no BP |
|---|---|---|---|---|
| 500,000 | 172.2 KB | 1.045x: 4 of 4; 1.03x: 3 of 4 | 1.030x: 4 of 4 (2 by the cycle step); 1.020x: 4 of 4 (2 by the cycle step, 1 by the erasure step) | does not apply (fewer rows than unknowns) |
| 1,000,000 | 250.0 KB | 1.03x: 4 of 4 | 1.020x: 4 of 4 (1 by the elimination step); 1.012x: 4 of 4 (1 by the elimination step) | 1.012x: 2 of 2; 1.008x: 2 of 2; 1.005x: 8 of 8 |
| 1,500,000 | 303.4 KB | 1.03x: 4 of 4 | 1.020x: 4 of 4 (2 by the cycle step) | does not apply (fewer rows than unknowns) |
| 2,000,000 | 344.4 KB | 1.03x: 4 of 4 | 1.030x: 4 of 4 (2 by the cycle step); 1.020x: 4 of 4 | does not apply (fewer rows than unknowns) |
| 2,500,000 | 377.6 KB | 1.03x: 4 of 4 | 1.030x: 4 of 4 (1 by the cycle step); 1.020x: 4 of 4 (1 by the flip search) | does not apply (fewer rows than unknowns) |
<!-- PAPER_TABLE_END -->

(The table is written by `mk_paper_table.py` from the result files: `python ../mk_paper_table.py` from `runs/`.) 1.02x was not tried at these points
before today, so the middle column is mostly new ground and not the new step's doing: at 1.02x BP alone
finished 13 of the 20 runs, the cycle finish 4, and the flip search, the LLR-based elimination and the
erasure finish one each. The one run the erasure finish took (500,000 differences) had a core of 74,266
columns with 1,736 set aside and 1,693 free; it was not a full list, the first candidate was the answer.
That call took 35 s; a BP run takes 5 to 11 minutes at these sizes.

## 4. Half of B different: no BP at all

When half of B is different the prior is 1/2 for every element and carries nothing. "Every row
satisfied" is then all there is, and it is a linear system in |B| unknowns with slightly more rows than
unknowns. The first set of the erasure finish, every column unknown, solves it directly; BP's output is
not used. The code of the table at n/d = 2 is soliton-shaped, which is the shape peeling wants, so
peeling does almost all of it.

**The paper's 1,000,000-difference point** (|B| = 2,000,000; `kd_big.jsonl`, `kd3.sh`, `kd4.sh`; one BP
sweep only, `ef=3`, with 64 dense rows, see below, counted in the cost):

| cost / limit | exact runs | what it took |
|---|---|---|
| 1.012x | 2 of 2 | peeling leaves at most 43 columns; 5 s per run |
| 1.008x | 2 of 2 | peeling leaves 9 and 35 columns; 5 s |
| 1.005x | 8 of 8 | in 6 runs peeling leaves at most 44 columns; in 2 it stops early and leaves 1.9 million, solved with 118 and 740 columns set aside; 5 to about 20 s (the step itself at most 15 s) |
| 1.003x | 0 of 5 | 187 to 804 free columns: the rows no longer determine the answer (`kd4.out`; batch stopped after 5 runs) |

For comparison, BP with all finishing steps on the same point: 4 of 4 at 1.020x in 6 minutes per run, 4 of
4 at 1.012x in 11 minutes (`ef_paper.jsonl`), and 1.03x was the lowest ratio tried before today. So this
point moves from 1.03x to 1.005x and decodes tens of times faster. 1.0045x is the design value of this
code, and the step fails right below it: for this code peeling, BP and exact solving all stop at the same
place. Going lower needs another code, not another decoder.

Where the last half percent goes: rows are filled at random, so with 6 elements per row on average
e^-6 = 0.25 % of the rows are empty and carry nothing. The rest is rows that repeat what other rows say.

**10,000 differences** (|B| = 20,000; `kd_dense.jsonl`, 24 runs per cell, no BP):

| | 1.017x | 1.013x | 1.009x |
|---|---|---|---|
| as is | 24 | 21 | 15 |
| 64 of the rows dense | 24 (1.016x) | 24 (1.012x) | 18 (1.008x) |
| 128 of the rows dense | 24 (1.015x) | 24 (1.011x) | 12 (1.007x) |

(The last column of the dense lines is `kd_dense2.jsonl`, final build. An earlier build without a bound on
the list got 21 instead of 18, with one run taking 14 minutes.)

At this size the sparse system leaves 0 to 80 free columns near "rows = unknowns" (`kd1.sh`: 52 to 133
free at 7 rows short, 0 to 76 at 73 rows over, 0 to 5 at 392 over; `kd1.sh` prints to the screen and no
result file is kept), more than the 22 that can be listed.

**Dense rows** (`ef_dense=r`, at most 128, off by default; counted in the cost). A row in which every
element takes part with probability 1/2 is useless to BP and removes exactly one free column. With r of
them the step settles up to r + 22 free columns without a list: the r rows are a small linear system in
the coefficients of the free columns. This is the same thing as a longer check that is a XOR of
per-element hashes. It buys about 0.5 % at 10,000 differences and nothing that matters at 1,000,000.

**Other dense rates.** Exact solving alone needs at least as many rows as unknowns, which is x >=
1 / h2(d/n): 1.006 at n/d = 2.2, 1.021 at 2.4, 1.044 at 2.635, 1.089 at 3. So it is the decoder for
n/d = 2 to about 2.3, and from 2.4 on BP has to supply the heavy columns first.

## 5. Sparse rates: not covered, and why

At n/d = 101 "all light columns unknown" is 55 % of the columns against rows numbering 8 % of them, so
the weight classes are skipped and only the uncertain-column sets are tried. Those fail (`dx5.sh`, three
runs at 10,000 differences): the columns with |LLR| < 25 number 13,000 to 38,000, their core has more
columns than rows (7,965 against 5,711 in one run), and 2,255 columns stay free. A second family of sets,
light columns that are decided one or are not a confident zero, was tried and fails the same way
(`ef_fam=1`, left in the code, off). The uncertain columns sit together in the same rows; that is why they
are uncertain.

At sparse rates most of the information is in the prior (99 to 1 at n/d = 101), and a step that ignores
the prior to gain exactness gives up more than it gains. The step that would work there has to search the
free combinations in order of likelihood, with the set size as the test. The existing LLR-based
elimination does that for one to three flips and fails on these runs because BP is confident in most
members of the wrong set. I did not build anything further for sparse rates.

What is left failing, as counted so far: at n/d = 101 about 1 run in 36 at 1.045x with 10,000 differences,
3 of 24 at 100,000 differences at 1.026x to 1.032x; 1 of 12 at n/d = 396. All are detected.

## 6. Cost of the step

When BP has converged or nearly so: one pass over the matrix and a small core, under 0.1 s for 20,000
elements and 2 to 3 s for 2,000,000. The worst case that ran to the end was a core of 1.9 million columns
with 740 set aside: 15 s. Memory is one bit per core row per set-aside column (limits `ef_imax=12000`
columns and `ef_mem=1000` MB; beyond them the set is skipped). When BP has failed outright the step
tries its sets in turn and gives up after seconds to a minute or two (at 2,000,000 elements).

## 7. One finishing step instead of four

After section 2 a BP run was followed by four steps: the flip search, the cycle finish, the LLR-based
elimination and the erasure finish. That is hard to explain and it was never checked which of them are
needed. This section is that check.

**How it was tested.** Simulator option `cmp=1`. Whenever BP alone has not given the
exact set, every chain in a list is tried from that same BP result, and the output line gives the exact
runs per chain. The chains are compared on identical runs and BP runs once. For the paper's points only
the runs that BP alone had not finished were run again, one by one (`cm4.jobs`).

**The one step** is the erasure finish with `ef_uni=1`. The shorthand `one=1` means: BP, then only this.
It differs from section 2 in three places:

1. **The ladder of unknown sets.** Every column first, as before. Then the sets that the LLR-based
   elimination used: the uncertain columns (|LLR| below 5, 8, 11, 14, 17, 20, 24) together with the
   columns of weight at most 3 next to an unsatisfied row, smallest set first. Then the weight classes of
   section 2. The middle part is cheap and is what a stalled BP run needs; putting it before the weight
   classes also made the step much faster at mid rates.
2. **Which column is set aside when peeling stops:** the one BP is surest of, instead of the heaviest. The
   columns that end up free are then reliable ones, and the answer rarely needs more than a few of them
   flipped. This is the ordering rule of ordered-statistics decoding.
3. **When more than 22 columns stay free:** besides the single flips and the full list over the 22 least
   reliable, an answer that flips two free columns (when at most 1,200 are free) or three (at most 128) is
   accepted, over up to 16 column orders of the dense system. Until 2026-11-23 the simulator counted this
   from the true answer instead of listing it. It is now carried out (section 9).

Everything else is section 2: peel, set columns aside, solve the small dense system, let the set size and
the 64-bit check choose.

**Exact runs per chain** (same BP results in every column of a row):

<!-- CMP_TABLE_BEGIN -->
| set | runs | BP alone | flip search + elimination (the chain before 2026-11-20) | the same + cycle finish | all four steps | elimination + erasure finish | erasure finish as in section 2, alone | one step |
|---|---|---|---|---|---|---|---|---|
| dense, n/d = 2 to 3, 10,000 differences | 360 | 132 | 246 | 252 | 327 | 327 | 321 | 329 |
| mid, n/d = 5 to 64, 10,000 differences | 128 | 85 | 111 | 111 | 111 | 110 | 110 | 111 |
| sparse, n/d = 101, 10,000 differences | 48 | 32 | 41 | 41 | 41 | 41 | 41 | 42 |
| the paper's points, 100,000 to 2,500,000 differences: only the runs BP alone did not finish | 25 | 0 | 17 | 24 | 25 | 25 | 25 | 25 |
| **all** | 561 | 249 | **415** | **428** | **504** | **503** | **497** | **507** |
| longest single call, seconds | | | 30 | 18 | 59 | 94 | 64 | 54 |
<!-- CMP_TABLE_END -->

What it says:

- **By count the one step is at least as good as all four steps on every set**: 507 against 504 in total,
  two more at dense rates, one more at the sparse rate, equal at mid rates and at the paper's points. It is
  not a superset run by run. At dense rates it settles four runs that the four steps do not and misses two
  that they do; all six are stalled BP runs (18 to 7,812 unsatisfied rows) at ratios at or below the edge
  of what works.
- **The flip search and the cycle finish are not needed.** The two-step chain "elimination, then erasure
  finish" has the same counts as the four-step chain everywhere except one run at mid rates (all rows satisfied, 3 wrong
  elements), which the flip search's codeword test settled; the one step settles that run too.
- **The chain before today loses most at dense rates**, as sections 1 to 3 said: 246 of 360 there
  against 329.
- At the sparse rate the extra run is one of the three small wrong sets of section 5 (5 unsatisfied rows,
  9 wrong elements) that no chain had settled. The other two stay unsettled. So section 5 still stands,
  with one failure fewer in 48 runs.

Run as the actual chain, without the comparison mode, the one step gives the same counts as its column
(`one1.sh`, `one_dense.jsonl`: 24, 24, 9 at n/d = 2.4 and 24, 23, 18 at n/d = 3). The 1,000,000-difference
point without BP is unchanged with it: 6 of 6 at 1.005x, 6 s per run (`kd5.sh`, `kd_big_one.jsonl`). The
final source also reproduces earlier lines with the new options off (not kept: the check script chk_one.sh and
its output; its lines repeated lines of `offgrid3.jsonl`, `ef_test.jsonl`, `ef_low.jsonl` and
`one_dense.jsonl`; `regress.sh` is the check of the source now).

**Time.** The last row of the table is the longest single call over all sets. For the one step it was
17 s on the dense set, 54 s at mid rates, 10 s at the sparse rate and 40 s at the paper's sizes, where
every call succeeded. The long calls at 10,000 differences are failed ones: when BP has stalled far from
the answer the step goes down its whole ladder. A BP run at the paper's sizes takes 5 to 11 minutes.

**What this means for describing the method.** After BP there is one step and one idea: declare a set of
elements unknown, keep BP's decision for the rest, solve the rows exactly for the unknown ones, and let
the check choose among what stays free. The step tries three kinds of unknown set in turn: everything,
the uncertain elements, the light elements.

## 8. Limits

- 2 to 8 runs per cell at the paper's sizes, 24 at 10,000 differences.
- The simulator's "the check agrees" is "no wrong element is left". With dense rows the check is assumed
  to be linear (a XOR of per-element hashes); nothing else depends on its form.
- No change to the table or to any code in it. The codes were designed for BP; a code designed for exact
  solving at n/d = 2 (fewer empty rows) is the way below 1.0045x there and was not tried.
- Sparse rates as in section 5.
- Section 7 compares chains on 16 to 24 runs per cell (one per job at the paper's sizes). Its runs were
  made while the two- and three-flip rule was still counted from the true answer; section 9 repeats the
  dense and mid-rate ones (488 runs) with the rule carried out.
- The real `two_party` code was not touched.

## 9. The short list, carried out (2026-11-23)

Item 3 of section 7 was the last place where the method's finishing step used the true answer for more than
the final test. It now does what a real decoder would do, and the trick that makes it cheap is the check
itself.

The 64-bit check is a XOR of one 64-bit hash per element. Bob has Alice's check and can compute the check of
his current answer. The XOR of the two is the XOR of the hashes of exactly the elements he still has wrong,
whichever they are. Call it the rest. After the exact solve, every free column stands for a fixed group of
elements that flip together, so every free column has one hash of its own (the XOR over its group). An
answer that flips one free column shows up as that column's hash being equal to the rest; an answer that
flips two as a pair of hashes whose XOR is the rest, which is one table lookup per free column; three, one
lookup per pair. With 1,200 free columns that is 1,200 lookups where a list would have had 720,000
candidates. A hit is expanded into the elements it flips and tested by set size and check like every other
candidate. The limits are as before: pairs when at most 1,200 columns are free, triples when at most 128,
up to 16 column orders.

The simulator keeps a self-check. For every column order it also works out from the true answer what the
list ought to find, and counts the cases where the list found something else. `osim` prints the three
counts (calls, answers given, disagreements) on stderr whenever the list was used.

**Check against the version before.** The binary from before the change and the new one were run with the
same arguments on 25 batches: the 15 dense and 8 mid-rate batches of section 7 (488 runs, the one step as
the actual chain; 439 exact in both versions), and the 36 runs of the paper's first point (below). Every
output line is the same except
one counter in one run (the number of candidates tried, 524,324 against 524,331; a failed attempt earlier
in that run now draws its column orders too, so a later one gets different ones). The list was called 262
times, gave the answer 12 times, and never disagreed with the true answer. `regress.sh` is unchanged and
passes. The earlier binary is not kept. What can be repeated from this folder: `one1.sh` gives the six
lines of `one_dense.jsonl`, which were made before the change, to the last digit, and `one3.sh` gives the
other 17 batches (`one_more.jsonl`).

**The paper's first point with the one step.** The 1.045x at 10,000 differences had been measured with the
older chain of steps (`h2p.jsonl`, `h3p.jsonl`). The same 36 runs with `one=1` (`one2.sh`, `one_10k.jsonl`):
35 of 36 exact, 27 by BP alone, the same run failing as before (seed 77, run 20: BP stalls with 35,000
rows unsatisfied, far from anything a finishing step can use). The finishing step took 0.2 s at most.

**Time.** A failed attempt now costs what a real decoder would pay: before, the simulator skipped the
column orders whenever the true answer was out of reach. On the 488 dense and mid-rate runs the longest
call of the step went from 25 s to 30 s (the same failed run at n/d = 12.4), and the total running time
changed by less than 1 %.

## 10. Closed chains (2026-11-23, option `ef_cw=1`)

**What was missed.** Section 7 concluded that the one step settles at least as many runs as the four
older steps together. On eight fresh runs at 100,000 differences (n/d = 11, 1.02x, `more1.sh`) it did
not: two failed. The chain comparison on those two (`cmp=1`, not kept) shows that every older chain with
the flip search settles both and the one step neither. The printout of the wrong sets:

| run | rows unsatisfied | wrong elements |
|---|---|---|
| seed 301, run 7 | 0 | three elements with two rows each; their three rows are each touched twice |
| seed 301, run 1 | 2 | the same kind of triangle, and one more two-row element with both its rows unsatisfied |

A triangle is three two-row elements on the row pairs (a, b), (b, c) and (a, c). Flipping all three
changes no row. BP settles on the side with fewer missing elements and is sure of it (|LLR| 26 to 29
here), so the triangle is in none of the step's unknown sets: its members are not uncertain, and they are
not next to an unsatisfied row. At dense rates the weight classes ("all light elements unknown") cover
such cases. At n/d = 11 they do not: the elements with up to three rows (765,000) outnumber the 493,000
rows, and with the two-row elements alone unknown (417,000) the exact solve has to set aside more columns
than its limit of 12,000. The older flip search had a test for exactly this (codewords of two or three
columns), which the one step had dropped.

**The lookup.** The step gets the case back with the device of section 9. Two or three two-row elements
whose rows cancel (twins on the same pair of rows, triangles) are few: the two-row elements form a sparse
graph on the rows, and a sparse random graph has a handful of triangles whatever its size. All of them are
listed once, each under the XOR of its members' check hashes. Then "this candidate plus one closed chain"
is a single lookup of what is left of the check, and it is done for every candidate the step tests anyway
(the particular solution of each unknown set and the listed combinations) and once at the start when
every row is satisfied. A hit is flipped and tested by set size and check as usual. The listing is skipped
when the two-row elements are too dense for it (very sparse rates, where a row holds hundreds of them);
longer chains and chains through three-row elements are not listed.

**Results** (`cw1.sh`, `cw_fix.jsonl`; 100,000 differences, 1.02x, `one=1 ef_cw=1`). The two runs above
are exact, each through one closed chain; the finishing step took 0.5 s and 0.6 s. On 16 fresh runs
(seed 321) all 16 are exact: 14 by BP alone and two by the finishing step, one of those through a closed
chain. So at this point the lookup is needed about once in ten runs, and with it all 38 runs made at
1.02x are exact (the 20 that were exact before did not need it).

It is opt-in (`ef_cw=1`) so that every recorded result stays reproducible; `regress.sh` is unchanged
and passes. It can only add exact runs: it is asked only about candidates that have just failed the test.
On the six dense batches of `one1.sh` the counts with it are the same as without (24, 24, 9, 24, 23, 18
of 24; check not kept); 15 of those runs are then settled through a chain, earlier than the weight classes
settled them before.

## Files

- Code (this folder): `osim.cpp` (the erasure finish `ef_finish`, the chain comparison `cmp=1`, `one=1`, and
  the wrong-set printout under `verbose=1`).
- Runners (`runs/`): `bin.sh` (build, binary kept in the Linux home directory), `tq.sh`, `tqv.sh` (one run
  with printout), `tqc.sh` (one run with the chain comparison), `kd2.sh` (no BP); `regress.sh` +
  `regress_expected.txt` (check that an edit of the source changes no result).
- Scripts and results (`runs/`): failure anatomy `dx1.sh`, `dx3.sh` (print to the screen), `dx2.sh` +
  `dx2_a.out` to `dx2_d.out`, `dx5.sh` + `dx5_6.out`, `dx5_13.out`, `dx5_18.out`; erasure finish `ef1.sh` +
  `ef_test.jsonl`, `ef4.sh` + `ef_low.jsonl`, `ef5.sh`, `ef5b.sh`, `ef5c.sh` + `ef_paper.jsonl`, `ef6.sh` +
  `ef_only.jsonl`; no BP `kd1.sh` (prints to the screen), `kd2a.sh` + `kd_dense.jsonl`, `kd2b.sh` +
  `kd_dense2.jsonl`, `kd3.sh` + `kd3.out`, `kd4.sh` + `kd4.out` (both also write `kd_big.jsonl`), `kd5.sh` +
  `kd_big_one.jsonl`; chain comparison (section 7) `cm1u.sh` + `cmp_dense_u.jsonl`, `cmu.sh` + `cm4.jobs` +
  `cmp_sparse_u.jsonl`, `cmp_paper_u.jsonl`, `cmp_mid_u.jsonl`; one step as the chain `one1.sh` +
  `one_dense.jsonl`.
- Tools (this folder, run from `runs/`): `python ../ef_summ.py <file>`, `python ../fails_all.py <files>`,
  `python ../cmp_summ.py <files>`; `python ../mk_paper_table.py` and `python ../mk_cmp_table.py` write the two
  tables of this note.

Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text above. Among
them: the first pass of the chain comparison without the one-step column (its runs are repeated in the
`cmp_*_u.jsonl` files) and the build checks of the source (replaced by `regress.sh`).
