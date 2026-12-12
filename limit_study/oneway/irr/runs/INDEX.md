# oneway/irr/runs: what is where

*Layout (2026-11-23): this folder holds the scripts and result files of the one-way method; code, tools and
notes are one level up in `oneway/irr/`, the design records of the mix table in `table/`. Scripts are run
with bash from anywhere (each finds the study folder itself); the Python tools are run from here as
`python ../<tool>.py`, the table tools from `table/` as `python ../../<tool>.py`. Development runs, logs and
duplicates were removed after a review on 2026-11-23; a file that a note marks not kept is not here.*

Notes: `../NOTES.md` (steps 1-2), `../NOTES_2026-11-19.md` (step 3), `../NOTES_TABLE.md` (step 4),
`../NOTES_ERASURE.md` (step 5), `../NOTES_2026-11-23.md` (the second message, small sizes, decoding
speed). Print a result file with `python ../summ.py <file>` (or `../ef_summ.py`,
`../cyc_summ.py`, `../cmp_summ.py`).

Names of the codes ("mixes"): A to F are defined in `../NOTES.md` ("Design of the weight mix"), P1 to P3,
N21 and the wider-margin R70, R50 in `../NOTES_2026-11-19.md`; the 48 codes of the table are in
`../mix_table.txt`. A result line does not carry the name: its `kdist` field is the mix itself.

## The numbers of REPORT.md Part 1

| what you are looking for | result file | script |
|---|---|---|
| Step 1, one bit per row, 1.24× | not here: `../../archive/binary/` | - |
| Step 2, mix E, 1.070×, 24 of 24 | `p4.jsonl` (seed 54, 12 of 12), `p3.jsonl` (seed 53, 12 of 12) | `p4run.sh`, `p3run.sh` |
| Step 3, mix P2: 1.045× 35 of 36, 1.039× 30 of 36, 1.058× 12 of 12 | the P2 lines (mix starts `2:0.2013`) of `h2p.jsonl` (seed 54, 12 runs a line) and `h3p.jsonl` (fresh seed 77, 24 runs a line), added up: 12 + 23, 12 + 18. `h1p.jsonl` and the first two lines of `h2p.jsonl` are the earlier mix P1 | `h2.sh`, `h3.sh`, `h1.sh` (via `q.sh`) |
| Step 3, design value about 1.01× at every rate | text of `../NOTES_2026-11-19.md` section 1; `../mix_table.txt` | `../de_lp.py` |
| Step 4, P2 off its rate: 8 % more at n/d = 51, breaks at 141 | `thr_grid.out` (design values), `rob.jsonl` (simulation) | `../thr_grid.py`, `rob.sh` (via `q.sh`) |
| Step 4, wider-margin mixes R70, R50 | `thr_grid2_fixed.out` | `../thr_grid2.py` |
| Step 4, table of 48 mixes, design values 1.004-1.012 | `../mix_table.txt`; `table/tab_*.jsonl` | `table/tab_run.sh`, `table/tab_F.sh`, `table/tab_S.sh`, `table/tab_Sfar.sh`, `table/tab_Sfar2.sh`; `../tpass.py`, `../tloop.py`; `../tab_build.py` |
| Step 4, interpolation within +0.3 % in all 47 steps | `table/tab_eval_0.jsonl`, `table/tab_eval_1.jsonl`, `table/tab_eval_2.jsonl`, `table/tab_eval_3.jsonl` | `../tab_eval.py`, `../tab_eval_summ.py` |
| Step 4, between table rates: 66 of 68 at 1.06×, 65 of 68 at 1.045×; n/d = 2.4 48 of 48 | `offgrid.jsonl`, `offgrid3.jsonl`, `dg24.jsonl` | `offgrid.sh`, `offgrid2.sh`, `offgrid3.sh`, `dg24.sh` |
| Table of eight points: 10,000 differences, 1.045× | `h2p.jsonl`, `h3p.jsonl` (the P2 lines at 8.45 rows, as in step 3) | `h2.sh`, `h3.sh` |
| 100,000 and 200,000 differences, 1.02×, 6 of 6 | `paper8f.jsonl` | `p8c.sh`, `p8e.sh` |
| 500,000, 1,500,000, 2,000,000, 2,500,000 differences, 1.02×, 4 of 4 | `ef_paper.jsonl` (table: `python ../mk_paper_table.py`) | `ef5.sh`, `ef5b.sh`, `ef5c.sh` |
| 1,000,000 differences, 1.005×, 8 of 8 without BP | `kd_big.jsonl`, `kd3.out`, `kd4.out` (1.003× 0 of 5) | `kd3.sh`, `kd4.sh` (via `kd2.sh`) |
| the same with the one step, 6 of 6 | `kd_big_one.jsonl` | `kd5.sh` |
| eight points at 1.045× and 1.03×, before the erasure finish; cycle finish | `paper8f.jsonl`, `paper8h.jsonl`, `cyc_big.jsonl` | `p8d.sh`, `p8g.sh`, `p8h.sh`, `cyc2.sh`, `cyc3.sh` |
| Step 5, 561 runs: one step 507, four steps 504, old chain 415 | `cmp_dense_u.jsonl`, `cmp_mid_u.jsonl`, `cmp_sparse_u.jsonl`, `cmp_paper_u.jsonl` (table: `python ../mk_cmp_table.py`) | `cm1u.sh`, `cmu.sh` with `cm4.jobs` and `tqc.sh` |
| Step 5, half of B different, 10,000 differences: 1.017× (was 1.05×) | `ef_low.jsonl` (before: `ef_test.jsonl`) | `ef4.sh`, `ef1.sh` |
| Step 5, BP at the 1,000,000 point: 1.03× (6 min), 1.012× (11 min) | `paper8f.jsonl`, `ef_paper.jsonl` | `p8d.sh`, `ef5.sh` |
| Step 5, failed runs are chains of weight-2 columns | `dx2_a.out`, `dx2_b.out`, `dx2_c.out`, `dx2_d.out`, `dx5_6.out`, `dx5_13.out`, `dx5_18.out` | `dx2.sh`, `dx5.sh`; `dx1.sh`, `dx3.sh` print to the screen (via `tqv.sh`) |
| The large points again on fresh seeds, eight runs each at 1.02× with `one=1`: 8 of 8 at 200,000, 500,000, 1,500,000, 2,000,000 and 2,500,000 differences; 14 of 16 at 100,000 (8 of 8 at 1.03×) | `paper_more.jsonl` | `more1.sh`, `more2.sh` (via `tq.sh`) |
| Real keys: parts of the Ethereum fifty-day pair, 16 of 16 exact at 1.03×, 13 of 16 at 1.02× | `real_keys.jsonl` (per ratio 8 lines with `keys_side` b and 8 with a; the ratio is `base_over_lb`) | `real2.sh` (1.03×), `real3.sh` (1.02×); both call `real1.sh` and need the part files written by `../../../twoway/fpdf/runs/eth_go_50d.sh` |
| The first point (10,000 differences, 1.045×) with the one finishing step: 35 of 36 | `one_10k.jsonl` | `one2.sh` (via `q.sh`) |
| 100,000 differences at 1.02× with the closed-chain lookup: the two failed runs exact, 16 of 16 on a fresh seed | `cw_fix.jsonl` | `cw1.sh` (via `tq.sh`, `ef_cw=1`) |
| Step 5, the short list carried out: same results as before on 524 runs | `one_dense.jsonl` (6 batches, made before the change and reproduced to the last digit), `one_more.jsonl` (17 batches), `one_10k.jsonl` | `one1.sh`, `one3.sh`, `one2.sh` |
| Step 2, coupling on top of the final sketch: 0 of 8 at 1.045× against 8 of 8 without | `sc_on_irr.jsonl` | `sc1.sh` (via `q.sh`) |
| The second message: sparse rates fail once in 12 to 36 runs | `h3p.jsonl`, `h2L.jsonl`, `offgrid.jsonl` (n/d = 396); on real keys at 1.02× the 1.02 lines of `real_keys.jsonl` | `h3.sh`, `h2.sh`; `offgrid2.sh`; `real3.sh` |
| The second message, both kinds: nine failed runs, all exact, none with more than one request | `fallback.jsonl` (in the order listed in `fb1.sh`) | `fb1.sh` (via `real1.sh`, `tq.sh`, `q.sh`) |
| The second message: real keys at 1.02×, 16 of 16 exact for 1.022× on average | `cost_over_lb` of the 13 exact 1.02 lines of `real_keys.jsonl` and of the first three lines of `fallback.jsonl` | `real3.sh`, `fb1.sh` |
| The second message as first tried, 1 % more rows only, on four failed runs (`../NOTES_TABLE.md` section 11) | `top_up.jsonl` | `top1.sh` |
| Not done: about 400 runs with a second message at small sizes; 1.07× on average at 3,000 differences, 1.11× at 1,000, 1.19× at 300 | `small.jsonl` (`fb_runs`, `cost_over_lb`; lines in the order listed in `sm1.sh`) | `sm1.sh` (via `q.sh`) |
| 1.16× at 1,000 differences in one message (192 of 192), the figure of the report before 2026-11-23 | `s4.jsonl`, `s4b.jsonl` | `s4.sh` |
| Not done: the first point decodes in 10 s on one thread, 4 s on six, 27 s before; larger instances 1.4 to 1.5 times faster | `speed.jsonl` (`avg_bp_secs`; the first point three times, the least counts) | `sp1.sh` |
| The row layout of BP leaves the first point at 35 of 36 | `one_10k_bpl.jsonl` (against `one_10k.jsonl`) | `sp1.sh` |

**Scripts of steps 3 and 4.** `h1.sh` writes `h1p.jsonl`, `h2.sh` writes `h2p.jsonl` and `h2L.jsonl`, `h3.sh`
writes `h3p.jsonl` (P2, seed 77, 24 runs; it waits until `rob.sh` has finished), `rob.sh` writes `rob.jsonl`; all
run through `q.sh`. The runs are described in `../NOTES_2026-11-19.md` sections 2 and 3. `thr_grid.out` and
`thr_grid2_fixed.out` are what `python ../thr_grid.py` and `python ../thr_grid2.py` print, run from here;
described in `../NOTES_2026-11-19.md` section 3 and `../NOTES_TABLE.md` section 3. `thr_grid.out` was made before the overflow fault of `de_lp.py` was
fixed (`../NOTES_TABLE.md`, section 3, fault 1): its nan entries (P2 at n/d = 141 and 201) and its overflow warnings are that fault.

## Every other file here

Runners (called by the scripts):

- `bin.sh`: builds the simulator `../osim.cpp` into `$HOME/cs_bin` when the source is newer; sourced by the others.
- `build.sh`: older build into /tmp/cs/irr, used by `s1.sh`, `p1.sh` and `p3run.sh`.
- `q.sh`: generic runner, mix given by hand.
- `p1.sh`: paper-scale runner, called by `p1run.sh`.
- `tq.sh`: runner that looks the mix up in the table (`../pick_mix.py`).
- `tqc.sh`: one run of a batch with the chain comparison (`cmp=1`).
- `tqv.sh`: one run of a batch again, with its wrong set printed.
- `kd2.sh`: runs without BP (every column unknown).
- `real1.sh`: runner for real keys (simulator option `keys=`): one run per part of a split snapshot pair.

Checks:

- `regress.sh` + `regress_expected.txt`: an edit of `osim.cpp` or `pick_mix.py` must not change any result.
- `regress_design.sh` + `regress_design_expected.txt`: the same for `../de_lp.py`, `../../../twoway/fpdf/de_mix.py` and `../pick_mix.py`.

Earlier steps (`../NOTES.md`):

- `p1run.sh` + `p1.jsonl`, `p2run.sh` + `p2.jsonl`: paper-scale batches 1 and 2 (seeds 51, 52), rows of the
  results table of `../NOTES.md` (batches 3 and 4, seeds 53 and 54, are in the Step 2 row above).
- `s1.sh` + `s1.jsonl`: mixes A and B at d = 1,000, before the elimination finish.
- `s2.sh` + `s2.jsonl`: d = 1,000, seed 61, mixes B, D and E with the hash-guided finish and codeword repair
  (the "before" column next to the `s4.jsonl` results); `s3.sh` + `s3.jsonl`: the same trials with a
  guess-and-restart step.
- `n1.sh` + `n1s.jsonl`, `n1p.jsonl`: mix N1 (repaired LP), small and paper scale.
- `r1.sh` + `r1s.jsonl`: mix R1, small scale.
- `g1.sh` + `g1.jsonl`, `g2.sh` + `g2.jsonl`: n/d = 21, mix G.
- `g3.sh` + `g3.jsonl`, `g4.sh` + `g4.jsonl`: n/d = 1001, mixes H and O, undamped.
- `g3_giveup150.jsonl`: the g3 setting with the default giveup=150, from an earlier version of `g3.sh` (named in its comment).
- `g5.sh` + `g5.jsonl`, `g6.sh` + `g6.jsonl`: n/d = 1001 with damping.

Table and finishing steps (`../NOTES_TABLE.md`, `../NOTES_ERASURE.md`):

- `smoke50.sh` + `smoke50.jsonl`: textbook mix at p = 1/2 (check of the design tool).
- `cyc1.sh` + `cyc_test.jsonl`: cycle finish on the small dense batches.
- `ef6.sh` + `ef_only.jsonl`: erasure finish alone after BP.
- `kd1.sh`: free columns without BP (prints to the screen).
- `kd2a.sh` + `kd_dense.jsonl`, `kd2b.sh` + `kd_dense2.jsonl`: 10,000 differences without BP, with dense rows.
- `one1.sh` + `one_dense.jsonl`: the one step run as the actual chain (two dense batches); `one3.sh` +
  `one_more.jsonl`: the same on the other dense batches and the mid-rate ones.

`table/` (design records of `../mix_table.txt`; run from inside `table/`):

- `table/tab_run.sh`: first start of chains A1, A2, B1, B2, C, D, E, U. `table/tab_F.sh`, `table/tab_S.sh` (one line each, no shebang:
  start them with bash from inside `table/`), `table/tab_Sfar.sh`, `table/tab_Sfar2.sh`: the other design runs.
- `table/tab_<name>.jsonl` (38 files), one line per designed rate, read by `python ../../tab_build.py [show]`:
  A1, A2, B1, B2, C, D, E, U = chains started by `table/tab_run.sh`; F = `table/tab_F.sh`; G = LP from the textbook mix
  at n/d = 2 (1.060); S = `table/tab_S.sh` (soliton end point); S-15 to S-20 = `table/tab_Sfar.sh`, `table/tab_Sfar2.sh`;
  T-9 to T-19 = `tpass.py tag=T` (second pass, grow 1.12, heavy 70); L-13 to L-20 = `tloop.py k=<k>`;
  V-9, V-10 = the second pass at k = -9, -10 again after the early-stop fix (T-9, T-10, L-13 and L-14 are
  the four runs that stopped at 1.06-1.08). After that fix, chains A1, A2, B1, B2, C, D, E and U were
  restarted at their third rate from the design reached so far, and F from its start; `table/tab_run.sh` is the
  first start only. The progress logs of all design runs are not kept.
- `table/tab_eval_0.jsonl` to `table/tab_eval_3.jsonl`: off-grid design values, from `python ../../tab_eval.py part=<i> of=<n>`;
  summary `python ../../tab_eval_summ.py`.
- `table/tab_p2.out`: the design value of P2 at n/d = 101 re-measured after the overflow fix (1.0089,
  `../NOTES_TABLE.md` section 3).
