# Two-way SetX: where things are

| where | what it is |
|---|---|
| `fpdf/` | The method in use: FP-DF, four messages (six where three unique elements meet on one fingerprint), built on the one-bit sketch of the one-way work. |
| `theory/` | The exact two-way limit (1.13 to 1.19 times the paper's bound, depending on the instance), and the best cost for a given number of messages. |
| `ROUND5.md` | Summary of the round that produced FP-DF, with its comparison against the other attempts. |
| `archive/` | Rounds 1 to 4 (the paper's back-and-forth made cheaper) and the two protocols of round 5 that were not adopted. Not needed to use `fpdf/`. `archive/README.md` gives the order; the round summaries are `archive/TWOWAY_REPORT.md`, `archive/ROUND3.md` and `archive/ROUND4.md`. |

The method and its results are described in `../REPORT.md`, Part 2.

## `fpdf/`: the method

| file | what it is |
|---|---|
| `fpdf.cpp` | The simulator. It starts with the protocol, message by message, and says which function does each part. |
| `de_mix.py` | The design tool for the code of message 1 (density evolution and a linear program). |
| `NOTES.md` | Everything measured, and how the protocol got to its present form. |
| `runs/build.sh`, `runs/run.sh`, `runs/ethrun.sh` | Build and run. The arguments are in the first lines of each. |
| `runs/regress.sh` | Re-runs a fixed set of small cases and compares every number with `runs/regress_expected.txt`. |

## `fpdf/`: everything else

| files | what they are |
|---|---|
| `runs/INDEX.md` | Which result file and script are behind which number, and one line on every other file of `runs/`. |
| `runs/*.sh`, `runs/*.jsonl` | One script per experiment and its results. |
| `summ.py`, `eth_table.py` | Print result files as tables. |
| `eth_split.cpp`, `eth_agg.py`, `runs/eth_go.sh`, `runs/eth_real.sh`, `runs/eth_part.sh` | The runs on the real Ethereum snapshot pairs: cut the two files into 128 parts, run each, add up. The stored result of the one-day pair is `runs/eth_real.jsonl` (one line per part) with the part sizes in `runs/eth_real_parts.txt`. The snapshot files are not in the repository. |
| `runs/eth_go_50d.sh` | The same for the fifty-day pair, with its own code for message 1 and the repair pass. Stored result: `runs/eth_50d.jsonl`, `runs/eth_50d_parts.txt`. |
| `eth_gentest.py`, `runs/eth_test.sh` | Test that pipeline on a small made-up pair. |
| `eth_thr.py` | Design values of the codes for the Ethereum shape. |
| `coincidence_mc.py`, `finder_mc.py`, `hash_check.py` | Small checks of single claims in the notes. |

## `theory/`

`ic_and.py` computes the limit (output in `runs/ic_and.out`), `staircase.py` the best cost for each number
of messages (`runs/staircase.out`). `NOTES.md` explains both.

## Before running anything

- A script is run with bash from anywhere: `bash fpdf/runs/run.sh ...`. It finds the study folder from its
  own location (the line `STUDY=...`), so the checkout can sit anywhere, in a path without spaces.
- The Python tools of a folder are called from inside its `runs/`: `python ../summ.py f1.jsonl`. Result
  files are read from and written to `runs/`.
- The simulators were built and run under Linux (WSL, g++ 13). The design tools need numpy.
- After editing `fpdf/fpdf.cpp`, `bash fpdf/runs/regress.sh` has to print `REGRESS_OK`.
- The totals of the stored Ethereum runs, from inside `fpdf/runs/`:
  `python ../eth_agg.py eth_real_parts.txt eth_real.jsonl` (one-day pair) and
  `python ../eth_agg.py eth_50d_parts.txt eth_50d.jsonl` (fifty-day pair). A new run needs the folder with
  the snapshot files: `SRC=<folder> bash fpdf/runs/eth_go.sh`, or `eth_go_50d.sh` for the fifty-day pair.
