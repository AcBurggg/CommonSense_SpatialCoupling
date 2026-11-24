# limit_study

One-way and two-way set intersection (SetX) with sketches, at a cost close to the information-theoretic
limit. This continues the CommonSense protocol of this repository and the first study in `../sc_study/`.

| setting | instance | CommonSense | this work |
|---|---|---|---|
| one-way, one message | the paper's eight test points (\|A\| = 1M, 10k to 2.5M differences) | 2.3-4.6× the limit | 1.005-1.045× |
| two-way | 1,000 unique elements per side, 100,000 common | 5.5× eq. (6), 9 messages (simulated) | 2.02×, 4 messages |
| two-way | the paper's Ethereum snapshots one day apart | 4.8× eq. (6), 5 rounds as the paper counts them | 1.77×, 4 messages |
| two-way | the paper's Ethereum snapshots fifty days apart | 7.1× eq. (6), 5 rounds | 1.75×, 6 messages |

Message counts include every message sent. In the paper a round is one message, and Alice's first sketch
is round one. A ping-pong exchange counted our way has two messages more than it has rounds, the notice
that decoding is over and its acknowledgement, so the 9 messages of the simulated row are 7 rounds. The
5 rounds of the Ethereum rows are the paper's own numbers.

The one-way method sends one parity bit per row of a sparse matrix whose column weights are designed by
density evolution, and decodes with BP followed by an exact solve. The two-way method (FP-DF) applies the
same sketch to hashed fingerprints and takes four messages, or six when three unique elements share a
fingerprint. [REPORT.md](REPORT.md) explains both, step by step from the paper's protocol, and shows that
eq. (6) is not reachable two-way: the exact limit is 1.13 to 1.19 times eq. (6) for these instances.

All results come from the simulators in this folder. The methods are not part of `two_party` yet.

## Layout

```
REPORT.md          the methods and the results
oneway/
  irr/             one-way method: simulator (osim.cpp), table of codes, design tools, notes
    runs/          experiment scripts and results; INDEX.md maps each reported number to its files
  theory/          density evolution and bounds for the one-bit sketch
  archive/         two earlier one-way sketches
twoway/
  fpdf/            two-way method FP-DF: simulator (fpdf.cpp), design tool, notes
    runs/          experiment scripts and results, with INDEX.md
  theory/          the exact two-way limit and the best cost for a given number of messages
  archive/         the earlier two-way protocols
```

`oneway/README.md` and `twoway/README.md` describe the individual files. The `NOTES*.md` files of each
folder hold the full measurements.

## Requirements

- Linux or WSL with bash and g++ (C++17; g++ 13 was used)
- Python 3 with numpy for the design tools

## Running

The run scripts build the simulator if needed and can be called from any directory. The path of the
checkout must not contain spaces.

```bash
# one-way: |B| = 1,010,000, 10,000 differences, 4 runs, seed 1, at 1.045x the limit, code taken from the table;
# the last three options switch on the second message after a failed run and the faster BP
bash oneway/irr/runs/tq.sh my_test.jsonl 1010000 10000 4 1 "1.045" interp one=1 ef_cw=1 topup=0.01 topup_chk=0.01 bpl=1

# two-way: 1,000 unique elements per side, 100,000 common
bash twoway/fpdf/runs/run.sh my_test.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=4 seed=1 topup_max=6
```

Each call appends one JSON line per batch to the named file in the method's `runs/` folder.
`python ../summ.py my_test.jsonl`, run from inside `runs/`, prints the file as a table.

## Reproducing the reported numbers

`oneway/irr/runs/INDEX.md` and `twoway/fpdf/runs/INDEX.md` list, for every number in the report, the
stored result file and the script that produced it. Re-running a script appends to or overwrites its
stored result file.

The runs on the two Ethereum pairs are stored per part in `twoway/fpdf/runs/eth_real.jsonl` (one day
apart) and `twoway/fpdf/runs/eth_50d.jsonl` (fifty days apart). To print their totals:

```bash
cd twoway/fpdf/runs
python ../eth_agg.py eth_real_parts.txt eth_real.jsonl
python ../eth_agg.py eth_50d_parts.txt eth_50d.jsonl
```

Repeating those runs needs the sorted snapshot files (see the README of the repository for the data):

```bash
SRC=<folder with the snapshot files> bash twoway/fpdf/runs/eth_go.sh        # one day apart
SRC=<folder with the snapshot files> bash twoway/fpdf/runs/eth_go_50d.sh    # fifty days apart
```

## Tests

```bash
bash oneway/irr/runs/regress.sh           # one-way simulator and code selection
bash twoway/fpdf/runs/regress.sh          # two-way simulator
bash oneway/irr/runs/regress_design.sh    # design tools (needs numpy)
```

Each re-runs a fixed set of small cases and prints `REGRESS_OK` if every number matches the stored
reference.

## References

- J. Meng, T. Yang, J. Xu. *CommonSense: Efficient Set Intersection (SetX) Protocol Based on Compressed Sensing.* arXiv:2510.19725, 2025.
- M. Braverman, A. Garg, D. Pankratov, O. Weinstein. *From information to exact communication.* STOC 2013.
