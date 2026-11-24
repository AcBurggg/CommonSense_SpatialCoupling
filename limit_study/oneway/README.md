# One-way SetX: where things are

| folder | what it is |
|---|---|
| `irr/` | The method in use: a one-bit sketch where the number of rows per element varies ("irregular"), BP, one exact finishing step. |
| `theory/` | Density evolution and bounds for the sketch, and the first quick probe that started the work. |
| `archive/` | Two earlier attempts that `irr/` replaced. Not needed to use the method. See `archive/README.md`. |

The method and its results are described in `../REPORT.md`, Part 1.

## `irr/`: the method

| file | what it is |
|---|---|
| `osim.cpp` | The simulator: Alice's one-bit sketch, Bob's BP decoder, the finishing step. It starts with a map of the method and of the file. Option `one=1` is the method as the report describes it; `ef_cw=1` adds the lookup for closed chains, `topup=`, `topup_chk=` and `retry=` the second message and the second BP attempt, `bpl=1` and `bpt=` the faster BP (all from 2026-11-23 and off by default, so that earlier results stay reproducible). |
| `mix_table.txt` | The table of codes: for 48 difference rates, how many rows an element takes. |
| `pick_mix.py` | Picks the code from the two set sizes alone, so both sides compute the same one. |
| `de_lp.py` | The design tool that produced the table (density evolution and a linear program). |
| `runs/bin.sh`, `runs/tq.sh`, `runs/q.sh` | Build and run. `tq.sh` looks the code up in the table; `q.sh` takes a code given by hand. The arguments are in the first lines of each. |
| `runs/regress.sh`, `runs/regress_design.sh` | Re-run a fixed set of small cases and compare every number with a stored reference (`*_expected.txt`). |

Notes, newest first: `NOTES_2026-11-23.md` (the second message after a failed run, small sizes, decoding
speed), `NOTES_ERASURE.md` (the finishing step; decoding without BP when half is different),
`NOTES_TABLE.md` (the table), `NOTES_2026-11-19.md` (denser rows), `NOTES.md` (the scheme and the first
results).

## `irr/`: everything else

| files | what they are |
|---|---|
| `runs/INDEX.md` | Which result file and script are behind which number, and one line on every other file of `runs/`. |
| `runs/*.sh`, `runs/*.jsonl`, `runs/*.out` | One script per experiment and its results. |
| `runs/real1.sh`, `runs/real2.sh`, `runs/real3.sh` | Runs on real keys (simulator option `keys=`): for a part of an Ethereum snapshot pair, one snapshot's entries are B and the entries both snapshots share are A. Results in `runs/real_keys.jsonl` (1.03 and 1.02 times the limit). |
| `runs/one2.sh`, `runs/cw1.sh`, `runs/top1.sh`, `runs/sc1.sh` | The loose ends closed on 2026-11-23 (`irr/NOTES_TABLE.md` section 11): the paper's first point with the one finishing step, the lookup for closed chains (`ef_cw=1`), the second message after a failed run, and spatial coupling put on top of the final sketch. |
| `runs/fb1.sh`, `runs/sm1.sh`, `runs/sp1.sh` | The three items of `irr/NOTES_2026-11-23.md`: the second message in both its kinds on every run that had failed (`runs/fallback.jsonl`), 300 to 3,000 differences (`runs/small.jsonl`), and decoding speed (`runs/speed.jsonl`, `runs/one_10k_bpl.jsonl`). |
| `runs/table/` | How the table was designed: the results of the design runs (`tab_*.jsonl`), the scripts that started them, and the check of how much the table loses between its entries (`tab_eval_*.jsonl`). |
| `mk_table.py`, `tloop.py`, `tpass.py`, `tab_build.py` | The table builders: design runs along a chain of rates, a second pass with fuller rows, collection into `mix_table.txt`. The design runs are started from inside `runs/table/` (`python ../../mk_table.py ...`) and write their results there; `tab_build.py` reads them from there. |
| `tab_eval.py`, `tab_eval_summ.py` | The check of the table between its entries. |
| `thr_grid.py`, `thr_grid2.py` | Design values of given codes at difference rates they were not designed for (output in `runs/thr_grid.out`, `runs/thr_grid2_fixed.out`). |
| `summ.py`, `*_summ.py`, `fails_all.py` | Print result files as tables. |
| `mk_cmp_table.py`, `mk_paper_table.py` | Write two tables of `NOTES_ERASURE.md` from the result files (they edit that file between its markers). |

## `theory/`

| files | what they are |
|---|---|
| `NOTES.md` | Thresholds of the sketch for regular and mixed row counts, what coupling does, lower bounds. |
| `de.cpp`, `bounds.cpp` | The density evolution and the bounds. |
| `modq_probe.cpp`, `PROBE_NOTES.md` | The first probe: a small simulator for sketches sent modulo a small number. The theory scripts use it to check density evolution against simulation. |
| `runs/` | The scripts. |
| `raw/` | Their results. |

## Before running anything

- A script is run with bash from anywhere: `bash irr/runs/tq.sh ...`. It finds the study folder from its
  own location (the line `STUDY=...`), so the checkout can sit anywhere, in a path without spaces.
- The Python tools of a folder are called from inside its `runs/`: `python ../summ.py g1.jsonl`. Result
  files are read from and written to `runs/`.
- The simulators were built and run under Linux (WSL, g++ 13). The design tools need numpy.
- After editing `irr/osim.cpp` or `irr/pick_mix.py`, `bash irr/runs/regress.sh` has to print `REGRESS_OK`.
  `irr/runs/regress_design.sh` does the same for the design tools.
