# Two-way: attempts that were replaced or not adopted

Nothing here is needed to use the method in `../fpdf/`. This is the record of how the two-way work got
there: for each attempt its notes, its code, and the result files behind the numbers its notes give.
`../../REPORT.md` Part 2 gives the short account; this file says where each piece is.

## In order

Costs are for 1,000 unique elements on each side and 100,000 in common, as a multiple of the paper's bound,
unless said otherwise. A round is one message after Alice's first sketch; the closing acknowledgement is
not counted. Where a count is given in messages, it includes every message sent.

| round | folders, in the order they build on each other | where it ended | result file behind that number | summary |
|---|---|---|---|---|
| 1 and 2 | `backtrack/`, `costlayer/`, `jointdec/`, `protocol/` (four separate approaches), then `combined/`, then `combined_bt/` | 2.76× in 7.5 rounds | `combined_bt/runs/results.jsonl`; fresh seeds in `combined_bt/verify/results.jsonl` | `TWOWAY_REPORT.md` |
| 3 | `firstmsg/`, `later/`, `r1sw/` (three changes on top of `combined_bt/`), put together in `round3/` | 2.51× | `round3/runs/final.jsonl` | `ROUND3.md` |
| 4 | `tune/`, `irregular/`, `honest/` (three changes on top of `round3/`), put together in `round4/` | 2.51× in 6.9 rounds (2.50× and 2.52× on two fresh seeds); with estimated set sizes and every run and message counted, 2.77× in 10.25 messages | `verify/verify_df.jsonl` (fresh seeds); the round's own runs, the 2.77× among them, are in `round4/runs/final.jsonl` | `ROUND4.md` |
| after 4 | `df/`: decode, then forward, still on the counting sketch | 2.60× in 5.5 messages | `df/runs/r2final.jsonl` | `df/NOTES.md` (results), `df/DF_NOTES.md` (analysis) |
| 5, not adopted | `cf/`: coarse counts first, then one one-way sketch per side | 2.25× in 7 messages | `cf/runs/headline.jsonl` | `cf/NOTES.md` |
| 5, not adopted | `c2f/`: FP-DF refined so that Bob learns less about Alice's elements | 1.66× on the Ethereum shape, in 6 to 8 messages (FP-DF: 1.72× in 4) | `c2f/runs/e1.jsonl` | `c2f/NOTES.md` |

`verify/` holds re-runs on fresh seeds that cut across folders: round 4 and DF (`verify_df.jsonl`), and
the two protocols of round 5 (`verify5.sh`, `verify5_df.jsonl`, with `cf/runs/verify5_cf.jsonl`).
The summary of round 5 itself is `../ROUND5.md`.

`TWOWAY_REPORT.md`, `ROUND3.md`, `ROUND4.md` and the notes of `df/`, `cf/` and `c2f/` end with a section
"Files behind the numbers" that maps their tables to result files.

## What is in a folder

| | |
|---|---|
| `NOTES.md` | What was changed and what it gave. `round3/` and `round4/` have none; their notes are `ROUND3.md` and `ROUND4.md`. |
| `sim.cpp` | The simulator of that attempt (`cf/cf2.cpp`; `c2f/c2f.cpp` with `core.h`). |
| `runs/` | The scripts that ran the experiments and their result files. |
| `verify/` | Where present: the re-run of the folder's claims on fresh seeds by an independent checker. |
| `*.py` | Small tools that print the result files as the tables of the notes (`cf/de_cf.py` is a design tool). |

## About the simulator copies

Rounds 1 to 4 keep the paper's counting sketch. Every `sim.cpp` there is a copy of the first study's
`sc_study/bidir_sim.cpp` with options added, and each folder builds on the one before, so the files are
long and mostly the same:

- `round4/sim.cpp` has all the options of `round3/`, `irregular/` and `honest/`.
- `round3/sim.cpp` has all the options of `combined_bt/`, `firstmsg/`, `later/` and `r1sw/`; `tune/` has
  no source of its own and builds `round3/sim.cpp`.
- `combined_bt/sim.cpp` has all the options of `combined/`, which has all those of `costlayer/`.
- `backtrack/`, `jointdec/` and `protocol/` each have options that exist in no later copy.

So to read the code of rounds 1 to 4, read `round4/sim.cpp`, and those three for their own ideas. The
earlier copies are kept because the scripts of their folders build them.

## State of the scripts

The scripts are kept as the record of the options behind each result file. Their paths were corrected so
that they run from the repository, but they were not all run again after the folder was rearranged. Some
result files were written by one-off commands and have no script; the notes say so where that is the case.
Most result lines store the options they were run with. `combined/runs/build.sh` also compiles the first
study's `bidir_sim.cpp` from the `sc_study` folder next to `limit_study`.
