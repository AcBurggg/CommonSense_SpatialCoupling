# twoway/fpdf/runs: which file holds which number

Run everything from inside this folder. `python ../summ.py <file>.jsonl` prints a result file as a table
(`python ../eth_table.py eth4.jsonl eth5.jsonl` for the Ethereum-shape batches). The scripts find the study
folder themselves and build the simulator with `build.sh`. Details and the full tables: `../NOTES.md`.
Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in `../NOTES.md`.

Names: η1 in the notes and below is the option `eta0`, the size of message 1 relative to its entropy. The
codes of message 1 (KS, KA, S8, EA to EH) are defined in the table of mixes in `../NOTES.md`; a result line
carries the mix itself in its `kd0` field, not the name.

## The numbers of REPORT.md Part 2

| what you are looking for | result file | script |
|---|---|---|
| sizes known, 1000 vs 1000: 4.076 KB = 2.02x in exactly 4 messages (144 of 144: the three lines with the KS mix at η1 ≥ 1.15); 2.00x at η1 = 1.13; all seven lines together are exact in 336 of 336 | `f1.jsonl` | `f1a.sh`, `f1b.sh` (both call `run.sh`) |
| unequal sizes, 200 vs 2000: 2.899 KB = 1.43x in 4 messages; 1.38x at η1 = 1.10 | `f3.jsonl` (first two lines) | `f3.sh` |
| estimated sizes: 1000 vs 1000 4.194 KB = 2.07x, 4.29 messages; margin 5 % / 10 % 2.11x / 2.17x; 200 vs 2000 1.45x / 1.55x | `f4.jsonl` | `f4a.sh` (c = 8, margin 0 and 5 %), `f4b.sh` (c = 8 margin 10 %, c = 6), `f4c.sh` (200 vs 2000, margin 0 and 10 %), `f4d.sh` (the 10 % line of `f4c.sh`, run in parallel; the file holds that line once); all call `run.sh` and repeat the commands of `f2.sh` and the last two of `f3.sh` on the same seeds |
| 10000 vs 10000, common 1M: 38.931 KB = 1.92x in 4 messages (S8, η1 1.10), 1.94x at 1.12; η1 1.08 line | `c7.jsonl` | `c7.sh`; `c8.sh` (η1 1.08, also writes into `c7.jsonl`) |
| Ethereum shape at 1/100: EH η1 1.10 21.007 KB = 1.72x in 4 messages, 15 of 15 EH runs exact; EA / EC wrong but consistent (finding 2) | `eth4.jsonl` (EA/EC lines at seed 201, one early EH line at seed 201, then the EH batches; `eth_table.py` names the mixes) | `eth6.sh` → `eth4.sh` → `ethrun.sh` |
| Ethereum shape at 1/1000: damping removes the non-starts; EC η1 1.20 1.884x | `eth3.jsonl` (undamped), `eth5.jsonl` (damped), `eth_trace.txt` | `eth3.sh`; `eth5a.sh` → `eth5.sh`; the trace was written by `eth_tr.sh`, which is not kept |
| repair pass (`repair=1`): dense test (2000 vs 6000, 50,000 common, c = 3) 1 of 32 exact without it, 32 of 32 with it (28 of them in 6 messages); 1000 vs 1000 with it 4.096 KB = 2.03x, 48 of 48 in 4 messages | `r1.jsonl` (three lines: dense test off, on; 1000 vs 1000 on) | `r1.sh` (calls `run.sh`) |
| 10000 vs 10000 with the repair pass, η1 1.08: 38.926 KB = 1.92x, 6 of 6 exact (4 runs in 4 messages, 2 in 6); its first three trials are those of the `c7` line that lost two | `c9.jsonl` | `c9.sh` (calls `run.sh`) |
| real Ethereum pair, 128 parts: 2.158 MB = 1.769x the limit, 4 messages, 128/128 exact, no top-up | `eth_real.jsonl` (one line per part), `eth_real_parts.txt` (part sizes); totals: `python ../eth_agg.py eth_real_parts.txt eth_real.jsonl` | `eth_go.sh` → `eth_real.sh` → `eth_part.sh` (needs the two snapshot files, which are not kept here) |

| real Ethereum pair fifty days apart, 128 parts, with the repair pass: 29.084 MB = 1.750x the limit, 6 messages, 128/128 exact, no top-up | `eth_50d.jsonl` (one line per part), `eth_50d_parts.txt` (part sizes); totals: `python ../eth_agg.py eth_50d_parts.txt eth_50d.jsonl` | `eth_go_50d.sh` → `eth_go.sh` → `eth_real.sh` → `eth_part.sh` (needs the two snapshot files) |

## The other files of this folder

Runners and checks:
- `build.sh`: builds the simulator `../fpdf.cpp` into /tmp/cs/fpdf.
- `run.sh`: generic runner, `run.sh <out.jsonl> key=value ...` (mix KS unless `kd0=` is given).
- `ethrun.sh`: the same for the Ethereum-shape batches (stderr to a `.err` file per batch).
- `regress.sh`, `regress_expected.txt`: a fixed reference set; checks that an edit to `fpdf.cpp` changes no result.
- `eth_test.sh`: pipeline test of the real-data scripts on generated files (`python ../eth_gentest.py`).

Earlier revisions of the final batches (for the before/after tables of `../NOTES.md`):
- `f2.jsonl` (`f2.sh`): estimated sizes before the catch-up rule; the last two lines of `f3.jsonl` are the 200 vs 2000 part of it.
- `f3b.sh`: the last line of `f3.sh` (200 vs 2000, estimated sizes, 10 % margin), run in parallel; it wrote into `f3.jsonl`, which holds that line once.
- `e1_v1.jsonl`: estimated sizes before the catch-up rule, c = 8, η1 1.17, seed 51, margins 0 / 5 % / 10 %; its first line is the 'before' cell of `../NOTES.md` (47/48, mean 4.85 messages, up to 16). `e1_v0.jsonl`: an earlier run of that first line (46/48, mean 4.88). Their script `e1.sh` is not kept.
- `c6.jsonl`: first `c7` line before the last revision (script not kept; `c7.sh` repeats its command).
- `e3.jsonl`: S8 at η1 1.15, seed 61, before the last revision (script not kept; `f1b.sh` runs the final line).
- `e2.jsonl` (`e2.sh`): c = 4 with the from-scratch resolution, 48/48, 4.127 KB.
- `h1.jsonl` (`h1.sh`): damping at 1000 vs 1000, η1 1.13: 48/48, 4.040 KB, same messages as without.
- `e12.sh`: the catch-up rule on systematic underestimates; prints to the terminal only, no result file is kept.

From earlier copies of the simulator, which are not kept; these files cannot be remade by a kept script:
- `c1.jsonl`, `c3.jsonl`, `c5.jsonl`: bucket factor c (4.19-4.24 KB for c = 6 to 16 at η1 1.20; c = 4 45/48).
- `c2.jsonl`: 200 vs 2000, including c = 24 (2.942 KB).
- `c4.jsonl`: 10000 vs 10000 with mix KS at η1 1.14 (39.87 KB = 1.97x).
- `b1.jsonl`: protocol v2 (44/48 at 2.24x).
- `d1.jsonl`, `d2.jsonl`: stalls of message 1 at c = 12, η1 1.15 (1 trial in 8; 1366 iterations).
- `c1`-`c5` record KB with 8192 bits; `../summ.py` converts them.
