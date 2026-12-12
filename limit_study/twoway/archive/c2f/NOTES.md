# C2F: coarse first, then fine (two-way, 5-6 messages)

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`. Commands are run from inside `runs/` (this folder has no Python tools); development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

Written 2026-11-19. Simulator `c2f.cpp` (+ `core.h`: the decoder of `../../fpdf/fpdf.cpp` with group
factors added), built by `runs/build.sh` into `/tmp/cs/c2f/c2f` inside WSL. Theory behind it:
`../../theory/NOTES.md`. Everything here is simulator-level and far less tested than FP-DF.

## Idea

FP-DF's waste is that Bob learns the fine fingerprints of Alice's unique elements (about 14 bits
each) and hands them back. C2F lets him learn only the coarse cell (about 9 bits each); the fine
part of every unique element then travels once, towards its owner.

## Protocol (the variant that works, `fine=3`)

M1 = x1 * max(a, b) coarse cells; every element is hashed to one cell, several elements per cell.

1. **A -> B, coarse sketch.** One-bit sketch of the Gray-coded counts mod 4 of all M1 cells. Bob
   subtracts his own counts and decodes, per cell: one element more on her side ("up"), one more on
   his ("down"), two, or equal. Decoded by BP (really executed).
2. **B -> A, designation + fine part for her.** The up cells as an entropy-coded subset of the M1
   cells (charged at log2 C + header, not executed), and, for those cells only, the XOR of a T-bit
   hash over his elements, sent bit plane by bit plane as short syndromes ("levels"; executed).
   Alice compares with her own sums and finds her unique element in each up cell.
3. **A -> B, fine part for him.** A plain one-bit sketch of her set without the unique elements she
   found, keyed by element, exactly as in the one-way protocol. Bob's variables are all his elements:
   prior 1/(his count) in a down cell, the prior of a hidden pair elsewhere. Rows touched by an
   element of hers that is still in the sketch (hidden pairs, cells she could not resolve) cannot be
   explained by him and are treated as unreliable rows. Decoded by BP (executed).
4. **B -> A, mismatch finder.** Reed-Solomon syndromes of a per-cell content hash over what he now
   presumes common (the finder of FP-DF, over coarse cells). The error value at a located cell is the
   content hash of what differs there, so a cell with exactly one unique element of hers is settled by
   her at once. Charged at 2 t m bits (t sized for the expected number of hidden pairs with a
   10^-4 tail, m = 24), not executed here; `../../fpdf/fpdf.cpp` executes the same finder.
5. **A -> B**, 6. **B -> A**: hashes, and for located cells that are not a single unique element of
   hers a from-scratch comparison (17 bits per element of hers in the cell; charged).

A *hidden pair* is one unique element of each side in the same coarse cell: the counts agree and
message 1 does not see it. Expected number a b / M1.

## Results (Ethereum shape at 1/100: 2,916,526 common, 3,403 vs 5,701; bound 12.199 KB)

Single runs, seed 1, T1 mix P2, message-3 mix `3:0.55,4:0.15,7:0.12,8:0.05,16:0.03,20:0.06,40:0.02,70:0.02`
(no weight-2 columns, not optimised), damp = 0.5 [the output files of these single development runs are
not kept; the six-seed batch below replaces them]:

| x1 | message 1 | 2 | 3 | 4 | 5-6 | total | of bound | messages |
|---|---|---|---|---|---|---|---|---|
| 128 (η1 1.12, η3 1.25) | 11.07 | 5.15 | 3.37 | 0.31 | 0.03 | 19.94 KB | **1.634x** | 6 |
| 64 (η1 1.10, η3 1.15) | 9.58 | 5.20 | 4.16 | 0.53 | 0.83 | 20.29 KB | 1.664x | 6 |
| 64 (η1 1.12, η3 1.25) | 9.75 | 5.20 | 4.48 | 0.53 | 0.40 | 20.36 KB | 1.669x | 6 |
| FP-DF, same shape (`../../fpdf`) | | | | | | | 1.72x | 4 |

**Six fresh seeds at x1 = 128** (η1 1.12, η3 1.25; `e1.jsonl`, `e1.err`): **6 of 6 exact, 20.26 KB =
1.661x on average**, 6 messages in three runs and 8 in three (two top-ups of message 1, one of the
finder). Per message: 11.07 / 5.17 / 3.35 / 0.31 / 0.23 KB plus 0.14 KB of top-ups. After message 3
Bob had 4 to 48 wrong decisions and the finder saw 19 to 75 cells (it is sized for 49).

In the x1 = 128 run: message 1 has 88,449 rows for 78,972 bits of entropy and decodes without a
top-up; message 2 is 31.4 Kbit of designation plus 9.4 Kbit for 3,360 up cells; message 3 has 26,842
rows, after which Bob has 2 wrong decisions among 2.9M elements and 22 unique elements of hers are
still unknown to her; the finder (sized for 50 cells) sees 23 cells, 21 of them settled by value.

These runs were flagged "not ok" by the simulator only because of a rule that has since been
relaxed (two common elements that Alice removed by a 16-bit hash coincidence; Bob sees such a
removal, because an element of his goes missing in a cell where she was to remove only her own,
and the cell is compared from scratch).

## What did not work

| variant | outcome |
|---|---|
| message 3 as level-coded hash sums over all cells (`fine=1`) | fails: hidden pairs are errors at unknown cells among one-bit unknowns at known cells; the elimination finish cannot separate them (same obstacle as the ambiguous buckets of FP-DF) |
| message 3 as a fingerprint-size Gray table (`fine=2`, 26M variables) | BP does not start at 1.22x (grp=0) or 1.38x (grp=1): 23M background cells forbid weight-2 columns, and without them the 5 % candidates do not start |
| message 3 keyed by element, x1 = 26 | 131 hidden pairs make 4 % of the rows unreliable; BP fails |
| message 3 keyed by element, only down-cell elements as variables, mixes with weight-2 columns | converges with 200-400 wrong decisions: weight-2 elements explain pairs of unreliable rows |
| the same with one "exactly one missing" factor per cell (`grp3=1`) | BP does not start at 1.6-1.8x the one-hot entropy; independent priors at 1.25x their (larger) entropy do |
| message 3 at η3 = 1.15 with the unoptimised mix, x1 = 128 | does not converge (x1 = 64 does) |
| small Gray table for message 3 (`fine=0`) | needed 1.65x |

fine=1 dev batch (dev.jsonl, removed): 1000 vs 1000, n=100000, x1=20, 12 trials seed 1: 6/12 ok, 3.92 KB =
1.94x, 8.67 msgs; all 6 failures in message 3.

## Where the bits go (x1 = 128)

Bound 97.6 Kbit. Useful information is delivered exactly once; the excess of 62 Kbit is:

| item | Kbit | % of bound |
|---|---|---|
| coarse cells of her unique elements reach Bob (the leak; 9.2 bits each) | 31.3 | 32 |
| code overhead of message 1 (η1 = 1.12 on 79 Kbit) | 9.5 | 10 |
| message 3: 26.8 Kbit for about 11.3 Kbit of information (independent priors instead of one-of-four, η3, unreliable rows) | 15.5 | 16 |
| message 2 fine part: 9.4 Kbit for 6.7 Kbit | 2.7 | 3 |
| finder, hashes, headers | 3.0 | 3 |

## What would still help, and by how much

* A code for message 3 designed for its two kinds of variables (one in four, and one in a hundred
  thousand) with unreliable rows: η3 1.25 -> about 1.1 saves 3 %.
* Using "one of g" in message 3 properly (16 % of the bound is spent there for 12 % of
  information). BP with a factor per cell does not start; level coding does it for message 2 but
  breaks on hidden pairs in message 3. Open.
* η1: a mix designed for the Gray sketch at this sparsity, 1.12 -> 1.06, saves 5 %.
* The leak itself is the price of three sketch messages with cell sketches
  (`../../theory/NOTES.md`: floor 1.27x for this message count). x1 trades it against hidden pairs
  and the fine part; the total is flat between x1 = 64 and 128.

A realistic target for this family is about 1.5x. Today it is 3.5 % better than FP-DF (1.66x against
1.72x), with 6-8 messages instead of 4 and more parts that are charged rather than executed. FP-DF
remains the protocol to use.

## Files

- Code: `c2f.cpp`, `core.h`.
- Runners (in `runs/`): `build.sh` (run it first; `t12.sh` does not build), `t12.sh` (six seeds at x1 = 128).
- Results (in `runs/`): `e1.jsonl` (one summary line), `e1.err` (per-trial lines).
- Tools: none; `e1.jsonl` is a single JSON line.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the text.
  - Not kept: levels.inc (included by nothing; its code is inlined in `c2f.cpp`).
  - Not kept: the test scripts t0.sh ... t11.sh, their outputs t10_*.out and t11.out, and dev.jsonl.

Options of the working variant: `fine=3 bg3=1 x1= eta1= eta3= kd1= kd3= T=16 damp=0.5`.

## Files behind the numbers

- C2F 6/6 exact, 20.26 KB = 1.661x on the Ethereum 1/100 shape, 6 or 8 messages -> `runs/e1.jsonl`,
  `runs/e1.err` -> `runs/t12.sh` (after `runs/build.sh`; code `c2f.cpp`, `core.h`).
- Single runs at seed 1 and the fine=1 dev batch -> no result file kept; recorded in the text above.
