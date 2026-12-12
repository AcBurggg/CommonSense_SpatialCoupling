# combined: costlayer's coding stack + jointdec's S_A containment check

*Layout (2026-11-23): code and notes are in this folder, scripts, result files and logs in `runs/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

`sim.cpp` is a copy of `../costlayer/sim.cpp` with opt-in additions. Checked with the final binary
(`repro_check.sh`, `smoke.sh`, output in `repro_check.log`):
- default flags reproduce `sc_study/bidir_sim.cpp` field for field (4 configurations, BP and MP,
  symmetric and asymmetric, small and full scale);
- costlayer's best command reproduces `costlayer/sim.cpp` field for field;
- `decoder=jd fp=sa commit_first=0.5 sa_strict=0 final_msg=0` (jointdec's conventions, exact
  counters) reproduces jointdec's totals, rounds and suspect counts exactly. (No result file is
  kept for this check: `smoke.sh` stops with `exit 0` after the costlayer comparison, so its
  jointdec part never runs, and `repro_check.log` holds only the two checks above.)

Raw lines: `results.jsonl` (final runs), `sw_eval.jsonl` (SW trade-off on the evaluation
instances), `stress.jsonl` (mod-q stress test), `sw_sweep.jsonl` (SW tuning on seed 1001, never on
an evaluation seed; written by `sw_sweep.sh`, `sw_sweep2.sh` and `sw_sweep3.sh`, tags swgrid, swgrid2, swgrid3). Each line records its binary and exact arguments. The other tuning rows on
seed 1001 (explore.jsonl) are not kept; all their numbers are in the Exploration table below.
`summarize.py` prints every table below except Exploration.

## Bottom line

Seeds 7, 13 and 424242, 8 trials each (24 instances per row). All rows decoded both sets on 24/24
instances with 0 silent errors.

| case | scheme | binary | KB | x LB | rounds |
|---|---|---|---|---|---|
| sym | baseline BP, ratio 7.0 | combined (default flags) | 11.04 | 5.46 | 7.00 |
| sym | costlayer best | costlayer | 7.14 | 3.53 | 8.08 (6.25 / 6.75 / **11.25**) |
| sym | jointdec best | jointdec | 7.34 | 3.63 | 5.00 |
| sym | combined v0 (costlayer stack, fp=end -> fp=sa) | combined | 6.23 | 3.08 | 7.08 (5.25 / 5.75 / 10.25) |
| sym | **combined, fewest bytes** | combined | **6.20** | **3.07** | **4.63** (4.50 / 4.88 / 4.50) |
| sym | combined, fewest rounds | combined | 6.36 | 3.14 | 4.21 |
| asym | baseline BP, ratio 5.0, max_rounds 40 | combined (default flags) | 7.68 | 3.77 | 7.08 |
| asym | costlayer best | costlayer | 3.91 | 1.92 | 6.17 |
| asym | jointdec best | jointdec | 4.25 | 2.09 | 3.12 |
| asym | combined v0 | combined | 3.62 | 1.78 | 4.33 |
| asym | **combined, fewest bytes** | combined | **3.61** | **1.77** | **3.46** |
| asym | combined, fewest rounds | combined | 3.72 | 1.83 | 3.12 |

LB = 2.02 KB (sym) and 2.03 KB (asym).

Symmetric: **-0.94 KB against costlayer (-13%) and -1.14 KB against jointdec**. The S_A check
alone (v0) gives -0.91 KB, close to the -0.8 KB the report expected. The SW decoder fixes cut the
rounds from 8.1 to 4.6 at no byte cost. Asymmetric: -0.30 KB against costlayer, and rounds drop
from 6.2 to 3.5.

The report's 6.3 KB target is met. The fewest-bytes setting already stays at or under 6 rounds on
every seed (worst seed average 4.88).

## Design

### 1. S_A containment check (`fp=sa`), ported from jointdec smf=0 verify=2

- Bob holds y, his commits x_B and the shared residual r = y - M x_B + M x_A. So he holds
  S_A = r - y + M x_B = M x_A, the per-row count of Alice's commits.
- **Each Bob turn**, after decoding, Bob sends:
  - an Elias-gamma count, always;
  - a b-bit hash of every committed element that is covered (S_A >= 1 on all k rows) and not yet
    queried.
- **Each Alice turn**, before decoding, Alice answers 1 bit per query: is the element in A?
  - Yes: the element is common. Both parties revert it in the same message and block it forever.
  - No: Bob certifies the element as B \ A and clamps it.
- **End game**, as in jointdec:
  - if Bob decoded last, his suspects rode on his final message, and Alice answers only if there
    were any;
  - otherwise Bob sends one verification message, and Alice answers only if it was non-empty.
  - If a verified revert leaves a nonzero residual (`sa_cont=1`), Bob resumes decoding. This
    never happened in the final runs (`continued` = 0).
- **Hash length** is the stricter one the verifier asked for: b = ceil(log2(ns |A| dB / 1e-7)),
  i.e. SMF's 1e-7/dB target per batch, about 54-57 bits per suspect.
- Every bit is counted:
  - suspect hashes, counts and answer bits;
  - the overflow list (next section);
  - the "residual is zero" final message (costlayer's convention; jointdec's runs leave it free);
  - the 128 bits of set hashes.
- **Header dropped.** costlayer's 17-bit |D| header on every message is not needed with fp=sa,
  because nothing sizes on it, so it is off.
- **Ported decoder options:**
  - `decoder=jd` is BP with the exact noise mass (from the centred mod-8 residues the party holds)
    plus the active-set schedule.
  - `commit_first` is jointdec's first-decode threshold.

### 2. The mod-8 problem (issue 1): how it is handled

Under `first=sw`, Alice sends planes 0-2 of M1_A, so Bob learns M1_A mod 8 and hence y mod 8
only. **Bob does not hold exact y.** The rest of the protocol (residuals, BP check nodes) also
runs mod 8. So Bob can compute only S_A mod 8, and a row with S_A = 8 would look empty. Two ways
out were considered:

- **Treat ambiguous rows as covered.** This does not work. Every empty row is ambiguous
  (S_A mod 8 = 0), so every committed element would become a suspect.
- **Overflow list (`sa_ovf=1`, used).** Alice knows S_A exactly, because it is the count of her
  own commits. Every Alice message therefore appends the list of rows where her count is >= 8:
  Elias-gamma count + 14-bit row index + gamma(floor(S_A/8) - 1) per row. The list is always
  empty in practice, so it costs 1 bit per Alice message (0.0003 KB per run). With it Bob's S_A
  is exact, and the containment test is complete by the same argument as in jointdec.

The simulator checks this on every Bob turn against the ground truth (diagnostics only):
- `sa_mismatch`: Bob's S_A differs from Alice's actual commit counts. Always 0.
- `missed_total`: a true pair that Bob's rule failed to flag, counted per check.
- `missed_naive_total`: the same for a naive rule that treats a residue of 0 as empty.
- `pairs_left_total`: true pairs still present at the end.

**Stress test** (`stress.sh`): n=20000, dA=dB=200, 64 trials per row.

| config | q | seed | ok | silent | missed | missed (naive) | pairs left | overflow rows | max S_A |
|---|---|---|---|---|---|---|---|---|---|
| SW stack, fp=sa, bp | 8 | 5 | 64/64 | 0 | 0 | 0 | 0 | 0 | 5 |
| SW stack, fp=sa, jd + cf 0.5 | 8 | 5 | 64/64 | 0 | 0 | 0 | 0 | 0 | 5 |
| SW stack, sa_ovf=0 (naive) | 8 | 5 | 64/64 | 0 | 0 | 0 | 0 | 0 | 5 |
| SW stack, fp=sa, bp | 8 | 6 | 64/64 | 0 | 0 | 0 | 0 | 0 | 5 |
| SW stack, fp=sa, jd + cf 0.5 | 8 | 6 | 64/64 | 0 | 0 | 0 | 0 | 0 | 5 |
| SW stack, sa_ovf=0 (naive) | 8 | 6 | 64/64 | 0 | 0 | 0 | 0 | 0 | 5 |
| protocol mod 4, overflow list | 4 | 5 | 64/64 | 0 | 0 | 172 | 0 | 272 | 5 |
| protocol mod 4, naive | 4 | 5 | **7/64** | **57** | 181 | 181 | 172 | - | 5 |
| protocol mod 3, overflow list | 3 | 5 | 64/64 | 0 | 0 | 744 | 0 | 2692 | 5 |
| protocol mod 3, naive | 3 | 5 | **0/64** | **64** | 1373 | 1373 | 688 | - | 5 |

What the stress test shows:
- **Mod 8 at these densities.** No row ever reached S_A = 8. The maximum was 5 over 384
  small-scale trials and 4-5 in every full-scale run, so the naive rule would also have been
  safe here. The overflow list makes the test correct by construction and costs 1 bit per
  message.
- **The mod-4 and mod-3 rows exercise the overflow path.** These use costlayer's `modq=q`
  protocol with the cost-model first message. Without the list, missed pairs turn into silent
  errors: the set hash cannot see a common pair, because it cancels in D_A - D_B. With the list,
  0 pairs are missed.

`silent_errors` in this binary is honest even with `sethash=1`: a wrong end state counts as
detected only if the signed multiset D_A - D_B is actually wrong. costlayer printed 0 silent
errors whenever sethash=1.

### 3. SW incremental redundancy (issue 2): diagnosis, fix, trade-off

Diagnosis (verbose=2 runs on the tuning seed; their scripts write no file and are not kept) of the
NACKs on the tuning seed found two causes. Neither is
a rate shortage.

1. **Plane 1: zero-information bits behave as erasures.**
   - In the symmetric case, the plane-1 bit of every row with odd y carries exactly zero prior
     information, because y and -y give opposite bits.
   - Two such bits that share all their checks (degree-2 variables) form a stopping set. BP
     leaves them at LLR 0 with an unsatisfied check and exactly 1 wrong bit, even though the
     syndrome leaves only 2 candidates.
2. **Weight-2 codewords in the near-regular construction.**
   - Two degree-2 variables can have the same two checks. BP can then settle on the wrong
     member of the pair: the syndrome is satisfied, 2 bits are wrong, and |LLR| is about 16.
   - Random incremental checks rarely touch these two bits, so one instance spent 20 NACK pairs
     on a single 2-bit error.

Two decoder-side and construction-side fixes follow. Both are counted, public and deterministic,
and neither adds a message.

- **`sw_list=10`: local list decoding.**
  - Bob fixes every bit with |LLR| > 0.5 and solves the remaining GF(2) system over the
    unreliable bits by Gaussian elimination.
  - He tests each of the <= 2^10 solutions against the plane hash.
  - The plane hash grows from 32 to 42 bits (+20 bits per run), so the false-accept probability
    stays <= 2^-32 per decode attempt.
- **`sw_nodup=1`: no weight-2 codewords.** The LDPC construction gives every degree-1 variable a
  second check, and moves one socket of any variable whose check set (size <= 2) duplicates
  another's. Same public seed, so Alice builds the same code.

SW stage on the 24 evaluation instances (`sw_eval.sh`, `sw_only=1`). The SW stage only changes
first-message bits and adds 2 messages per NACK; the rest of the protocol does not depend on it.
The "protocol total" columns therefore add the measured rest of the fewest-bytes run (sym: 2.66 KB
and 4.30 rounds; asym: 0.67 KB and 3.13 rounds). The two rows marked "measured" were also run end
to end and match.

| case | SW setting (alpha1 / alpha2 / inc) | decoder fixes | first KB | SW msgs | protocol KB | protocol rounds |
|---|---|---|---|---|---|---|
| sym | 1.08 / 1.5 / 0.01 (costlayer) | no | 3.550 | 2.67 | 6.21 (measured v0: 6.23) | 6.97 (v0: 7.08) |
| sym | 1.16 / 1.8 / 0.01 | no | 3.703 | 1.58 | 6.37 | 5.88 |
| sym | 1.25 / 2.0 / 0.01 | no | 3.853 | 1.42 | 6.52 | 5.72 |
| sym | **1.08 / 1.5 / 0.03** | list + nodup | **3.537** | 0.33 | **6.20 (measured)** | **4.63** |
| sym | 1.12 / 1.5 / 0.03 | list + nodup | 3.583 | 0.25 | 6.25 | 4.55 |
| sym | 1.12 / 1.8 / 0.03 | list + nodup | 3.640 | 0.00 | 6.30 | 4.30 |
| sym | 1.16 / 1.8 / 0.03 | list + nodup | 3.690 | 0.08 | 6.35 | 4.38 |
| sym | 1.25 / 2.0 / 0.03 | list + nodup | 3.840 | 0.00 | 6.50 | 4.30 |
| asym | 1.08 / 1.5 / 0.01 (costlayer) | no | 2.943 | 1.00 | 3.61 (v0: 3.62) | 4.13 (v0: 4.33) |
| asym | 1.16 / 1.8 / 0.01 | no | 3.117 | 2.58 | 3.78 | 5.71 |
| asym | 1.25 / 2.0 / 0.01 | no | 3.250 | 0.00 | 3.92 | 3.13 |
| asym | **1.08 / 1.5 / 0.03** | list + nodup | **2.943** | 0.33 | **3.61 (measured)** | **3.46** |
| asym | 1.12 / 1.5 / 0.03 | list + nodup | 2.980 | 0.00 | 3.65 | 3.13 |
| asym | 1.12 / 1.8 / 0.03 | list + nodup | 3.060 | 0.00 | 3.73 | 3.13 |
| asym | 1.25 / 2.0 / 0.03 | list + nodup | 3.250 | 0.00 | 3.92 | 3.13 |

What the table shows:
- **Raising the rate alone helps little, and not monotonically.** On sym, alpha 1.25/2.0 still
  needs 0.7 NACKs per run, and on asym 1.16/1.8 is worse than 1.08/1.5. The failures are
  structural (stopping sets, weight-2 codewords), not a rate shortage.
- **Without the decoder fixes**, the cheapest setting that meets rounds <= 6 is 1.16/1.8, at
  +0.16 KB (6.37 KB, 5.9 rounds).
- **With the fixes**, the 1.08/1.5 margins already give 0.33 SW messages per run, and 1.12/1.8
  removes every NACK on these 24 instances for +0.10 KB.
- **Tuning noise.** On the tuning seed (48 instances) the same pattern held: list + nodup took the
  sym NACK pairs from 1.19 to 0.06 per run (`sw_sweep.jsonl`, tags swgrid2 and swgrid3; scripts `sw_sweep2.sh` and `sw_sweep3.sh`). One caveat: on the tuning seed, asym at 1.08/1.5 with
  list + nodup still needed 0.6 NACK pairs, against 0.17 here, so the per-setting numbers are
  noisy at 24-48 instances.

**Recommended settings** (both on the jd + fp=sa + ctx=1 + sethash + commit_llr=1 stack):

| goal | symmetric | asymmetric |
|---|---|---|
| fewest bytes | ratio 7.5, SW 1.08/1.5/0.03 + list + nodup: **6.20 KB, 4.63 rounds** | ratio 5.0, same SW: **3.61 KB, 3.46 rounds** |
| bytes with rounds <= 6 | the same setting: its worst seed average is 4.88 rounds. Without the decoder fixes: 1.16/1.8/0.01, 6.37 KB, 5.9 rounds | the same setting (3.46 rounds) |
| fewest rounds | + SW 1.12/1.8 + commit_first=0.5: 6.36 KB, 4.21 rounds | SW 1.12/1.8 (+ cf 0.5): 3.72 KB, 3.12 rounds |

## Per-message breakdown (fewest-bytes symmetric, mean of the 3 seeds, KB per run)

| message | KB | share |
|---|---|---|
| first message (SW): plane 0 raw 1.88 + plane 1 1.33 + plane 2 0.33, incl. 42-bit plane hashes and NACK increments | 3.54 | 57% |
| r1 (Bob -> Alice) residual, Skellam rANS | 2.12 | 34% |
| r1 suspect count (gamma) | ~0.000 | 0% |
| r2 (Alice -> Bob) residual, context coder, + answers + overflow bit | 0.38 | 6% |
| r3 (Bob, in 29% of runs) residual + suspect hashes | 0.04 | 1% |
| final message ("residual zero") + end-game suspect hashes / answers | 0.11 | 2% |
| set hashes h(A), h(D_A) | 0.016 | 0% |
| **total** | **6.20** | |

The whole containment check (all suspect hashes, counts, answer bits and overflow lists) costs
0.11-0.16 KB, against costlayer's end check at 1.05 KB. That is 16-22 suspects per run, of which
10-13 are true pairs: the commit_llr=1 decoder makes fewer hallucinations than jointdec's
commit_first=0.5 run, which has about 40 suspects. Per run the remaining cost is first message 57%
and r1 34%. The report's next levers (backtrack's bt decoder to shrink l, and Slepian-Wolf coding
of r1) are untouched.

Asymmetric fewest bytes: first 2.95 KB (82%), r1 0.63, r2 0.01, verification 0.003, hashes 0.016,
total 3.61 KB.

## Final results (per seed; `results.jsonl`)

| tag | binary | seed | ok | silent | rounds | KB | x LB | first | resid | check / verify / SMF | SW NACKs |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sym_baseline_bp | combined | 7 | 8/8 | 0 | 7.00 | 11.08 | 5.48 | 4.35 | 4.08 | 2.650 | - |
| sym_baseline_bp | combined | 13 | 8/8 | 0 | 7.00 | 11.14 | 5.51 | 4.35 | 4.17 | 2.620 | - |
| sym_baseline_bp | combined | 424242 | 8/8 | 0 | 7.00 | 10.89 | 5.38 | 4.35 | 3.99 | 2.550 | - |
| sym_costlayer_best | costlayer | 7 | 8/8 | 0 | 6.25 | 7.12 | 3.52 | 3.53 | 2.50 | 1.056 | 0.50 |
| sym_costlayer_best | costlayer | 13 | 8/8 | 0 | 6.75 | 7.14 | 3.53 | 3.54 | 2.53 | 1.049 | 0.62 |
| sym_costlayer_best | costlayer | 424242 | 8/8 | 0 | 11.25 | 7.17 | 3.54 | 3.58 | 2.51 | 1.058 | 2.88 |
| sym_jointdec_best | jointdec | 7 | 8/8 | 0 | 5.00 | 7.28 | 3.60 | 4.35 | 2.71 | 0.208 | - |
| sym_jointdec_best | jointdec | 13 | 8/8 | 0 | 5.00 | 7.41 | 3.67 | 4.35 | 2.81 | 0.243 | - |
| sym_jointdec_best | jointdec | 424242 | 8/8 | 0 | 5.00 | 7.34 | 3.63 | 4.35 | 2.76 | 0.225 | - |
| sym_comb_v0 | combined | 7 | 8/8 | 0 | 5.25 | 6.21 | 3.07 | 3.53 | 2.50 | 0.154 | 0.50 |
| sym_comb_v0 | combined | 13 | 8/8 | 0 | 5.75 | 6.21 | 3.07 | 3.54 | 2.53 | 0.129 | 0.62 |
| sym_comb_v0 | combined | 424242 | 8/8 | 0 | 10.25 | 6.27 | 3.10 | 3.58 | 2.51 | 0.168 | 2.88 |
| sym_comb_bytes | combined | 7 | 8/8 | 0 | 4.50 | 6.20 | 3.07 | 3.53 | 2.50 | 0.154 | 0.12 |
| sym_comb_bytes | combined | 13 | 8/8 | 0 | 4.88 | 6.20 | 3.07 | 3.55 | 2.52 | 0.114 | 0.38 |
| sym_comb_bytes | combined | 424242 | 8/8 | 0 | 4.50 | 6.20 | 3.07 | 3.53 | 2.50 | 0.157 | 0.00 |
| sym_comb_rounds | combined | 7 | 8/8 | 0 | 4.12 | 6.36 | 3.15 | 3.64 | 2.45 | 0.258 | 0.00 |
| sym_comb_rounds | combined | 13 | 8/8 | 0 | 4.12 | 6.34 | 3.14 | 3.64 | 2.47 | 0.218 | 0.00 |
| sym_comb_rounds | combined | 424242 | 8/8 | 0 | 4.38 | 6.37 | 3.15 | 3.64 | 2.45 | 0.260 | 0.00 |
| asym_baseline_bp | combined | 7 | 8/8 | 0 | 7.12 | 7.58 | 3.73 | 3.60 | 1.55 | 2.420 | - |
| asym_baseline_bp | combined | 13 | 8/8 | 0 | 7.12 | 7.74 | 3.81 | 3.60 | 1.62 | 2.520 | - |
| asym_baseline_bp | combined | 424242 | 8/8 | 0 | 7.00 | 7.71 | 3.79 | 3.60 | 1.61 | 2.490 | - |
| asym_costlayer_best | costlayer | 7 | 8/8 | 0 | 6.00 | 3.91 | 1.92 | 2.94 | 0.65 | 0.290 | 0.50 |
| asym_costlayer_best | costlayer | 13 | 8/8 | 0 | 6.00 | 3.91 | 1.92 | 2.94 | 0.66 | 0.288 | 0.25 |
| asym_costlayer_best | costlayer | 424242 | 8/8 | 0 | 6.50 | 3.90 | 1.92 | 2.95 | 0.65 | 0.284 | 0.75 |
| asym_jointdec_best | jointdec | 7 | 8/8 | 0 | 3.00 | 4.25 | 2.09 | 3.60 | 0.64 | 0.000 | - |
| asym_jointdec_best | jointdec | 13 | 8/8 | 0 | 3.25 | 4.25 | 2.09 | 3.60 | 0.65 | 0.002 | - |
| asym_jointdec_best | jointdec | 424242 | 8/8 | 0 | 3.12 | 4.25 | 2.09 | 3.60 | 0.64 | 0.002 | - |
| asym_comb_v0 | combined | 7 | 8/8 | 0 | 4.12 | 3.62 | 1.78 | 2.94 | 0.65 | 0.012 | 0.50 |
| asym_comb_v0 | combined | 13 | 8/8 | 0 | 4.12 | 3.63 | 1.78 | 2.94 | 0.66 | 0.007 | 0.25 |
| asym_comb_v0 | combined | 424242 | 8/8 | 0 | 4.75 | 3.62 | 1.78 | 2.95 | 0.65 | 0.006 | 0.75 |
| asym_comb_bytes | combined | 7 | 8/8 | 0 | 3.50 | 3.61 | 1.77 | 2.95 | 0.64 | 0.000 | 0.25 |
| asym_comb_bytes | combined | 13 | 8/8 | 0 | 3.50 | 3.61 | 1.77 | 2.94 | 0.65 | 0.003 | 0.12 |
| asym_comb_bytes | combined | 424242 | 8/8 | 0 | 3.38 | 3.60 | 1.77 | 2.94 | 0.64 | 0.002 | 0.12 |
| asym_comb_rounds | combined | 7 | 8/8 | 0 | 3.00 | 3.72 | 1.83 | 3.06 | 0.64 | 0.000 | 0.00 |
| asym_comb_rounds | combined | 13 | 8/8 | 0 | 3.25 | 3.72 | 1.83 | 3.06 | 0.65 | 0.003 | 0.00 |
| asym_comb_rounds | combined | 424242 | 8/8 | 0 | 3.12 | 3.72 | 1.83 | 3.06 | 0.64 | 0.002 | 0.00 |

Notes on the table:
- KB is `avg_total_best_KB`: all messages, with the best residual coder per message.
- The "check / verify / SMF" column has a different meaning per binary:
  - baselines: SMF fingerprints + resolve pairs;
  - costlayer: its end check;
  - jointdec and combined: the S_A verification, including the overflow lists.
- In every combined row: `missed_total` = 0, `pairs_left_total` = 0, `sa_mismatch` = 0,
  `hash_detected` = 0, `continued` = 0, `sw_fail` = 0, and max S_A is 4-5.
- The parents' rows match the numbers measured before this study on seed 424242: costlayer 7.17 KB
  in 11.25 rounds, jointdec 7.34 KB in 5.0 rounds, baseline 10.89 KB in 7 rounds.

## Exploration (tuning seed 1001, 6 trials)

The raw rows (explore.jsonl) are not kept; this table holds every number they gave, and the chosen
settings are in `final.sh`. No result file is kept for these numbers; `run.sh` with the table's
settings and `seed=1001 trials=6` can recompute them (its default output, explore.jsonl, is not kept and would be created anew).

| config (all fp=sa on the costlayer SW stack, original SW unless noted) | ratio | KB | rounds |
|---|---|---|---|
| costlayer reference (fp=end) | 7.5 | 7.11 | 6.33 |
| bp, commit_llr 1 | 7.5 | 6.21 | 5.33 |
| bp, commit_llr 1 | 7.0 | 6.24 | 6.17 |
| jd, commit_llr 1 | 7.5 | 6.21 | 5.17 |
| jd, commit_llr 1 | 7.0 | 6.21 | 6.33 |
| jd, commit_llr 1 | 8.0 | 6.28 | 5.17 |
| jd, commit_llr 2 | 7.5 | 6.20 | 5.50 |
| bp, commit_first 0.5 | 7.5 | 6.27 | 5.17 |
| jd, commit_first 0.5 | 7.5 | 6.25 | 5.00 |
| jd, commit_first 0.5 | 7.0 | 6.29 | 6.17 |
| jd + list + nodup, SW 1.08/1.5/0.03 | 7.5 | 6.20 | 4.50 |
| same + commit_first 0.5 | 7.5 | 6.24 | 4.33 |
| asym: jd + list + nodup, 1.08/1.5/0.03 | 5.0 | 3.62 | 3.50 |
| asym: same, SW 1.12/1.8 | 5.0 | 3.73 | 3.17 |
| asym: same + cf 0.5 | 4.5 | **0/6** (threshold unchanged) | - |

## What worked, what did not (with numbers)

**Worked:**
- **The S_A check on the costlayer stack: 7.11 to 6.21 KB** on the tuning seed (no result file
  is kept for the tuning-seed rows), and 7.14 to 6.23 on the evaluation seeds (`results.jsonl`). It also saves about 1 protocol round: the end check's 1-2 extra
  messages become 1 verification message.
- **SW list decoding + weight-2-free construction:** SW NACKs per run go from 1.33 to 0.17 (sym)
  and from 0.50 to 0.17 (asym) on the evaluation instances, for +20 bits.

**Did not help, or failed:**
- **jd decoder vs bp under fp=sa:** a wash in bytes (6.21 vs 6.21) and 0.15 fewer rounds.
- **commit_first=0.5** (jointdec's best) on this stack costs +0.04 to +0.16 KB, because its extra
  hallucinations become extra 55-bit suspects. It saves about 0.3-0.4 rounds, so it appears only
  in the fewest-rounds setting.
- **Ratio:** 7.0 and 8.0 are no better than 7.5. The optimum is flat over 7.0-7.5.
- **Raising SW margins alone** (sw_alpha up to 1.25, sw_alpha2 up to 2.5) is non-monotone and
  sometimes worse. At sw_alpha2=2.5, plane-2 NACKs rise to 0.56 per run on the tuning seed, and
  some settings hit hard SW failures (40 NACKs, 1-2 of 48 instances; asym at 1.08/1.5-2.5 and
  1.12-1.25/2.5, sym ratio 7.0 at 1.08/2.0 and 1.20-1.25). With both fixes, no hard failures were seen.
- **Wider list threshold (sw_list_thr=2) and a lower prior clamp (sw_clamp=15)** did not change
  anything (`sw_sweep.jsonl`, tag swgrid2; script `sw_sweep2.sh`).
- **The asymmetric threshold did not move:** ratio 4.5 is 0/6 with the combined stack.

## Reproduce

```bash
# in WSL, from inside runs/ (binaries go to WSL /tmp/cs/<name>/sim). From Git Bash on the host,
# prefix each line with: MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu --
bash build.sh            # builds combined (and costlayer, jointdec, sc_study/bidir_sim.cpp if missing)
bash repro_check.sh      # default flags == sc_study/bidir_sim.cpp
bash smoke.sh            # costlayer flags == costlayer/sim.cpp (it stops there: exit 0)
bash stress.sh           # issue 1 stress test -> stress.jsonl
bash sw_eval.sh          # SW trade-off on the evaluation instances -> sw_eval.jsonl
bash sw_sweep.sh; bash sw_sweep2.sh; bash sw_sweep3.sh     # SW tuning on seed 1001 -> sw_sweep.jsonl
bash final.sh 7; bash final.sh 13; bash final.sh 424242     # -> results.jsonl
python3 -I ../summarize.py all
```

Do not start several scripts at once right after a WSL restart. Each one rebuilds missing binaries,
and concurrent rebuilds caused "Text file busy" for 5 runs, which a one-time repair script (not kept) re-ran.

Files. Code: `sim.cpp`; the parents `../costlayer/sim.cpp` and `../jointdec/sim.cpp` are built by
`build.sh` for the comparison rows. Runners: `runs/build.sh`, `runs/run.sh` (`bash run.sh <tag>
<binary> args...`), `runs/final.sh`, `runs/stress.sh`, `runs/sw_eval.sh`, `runs/sw_sweep.sh`, `runs/sw_sweep2.sh`, `runs/sw_sweep3.sh`, `runs/repro_check.sh`,
`runs/smoke.sh`. Results: `runs/results.jsonl`, `runs/sw_eval.jsonl`, `runs/stress.jsonl`,
`runs/sw_sweep.jsonl`, `runs/repro_check.log` (output of `repro_check.sh` and `smoke.sh`). Tools:
`summarize.py`. Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are
in the text.

The best commands:

```bash
# symmetric, fewest bytes (6.20 KB, 4.6 rounds)
sim n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 matrix=uniform ratio=7.5 ctx=1 first=sw sethash=1 \
    sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa decoder=jd commit_llr=1 \
    sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03
# asymmetric, fewest bytes (3.61 KB, 3.5 rounds)
sim n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 matrix=uniform ratio=5.0 ctx=1 first=sw sethash=1 \
    sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa decoder=jd commit_llr=1 \
    sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 max_rounds=40
# fewest rounds: replace the SW margins with sw_alpha=1.12 sw_alpha2=1.8 and add commit_first=0.5
```

New keys:
- `fp=sa`;
- `sa_ovf`, `sa_hash`, `sa_strict`, `sa_cont`;
- `decoder=jd`, `noise=exact`, `active_tol`, `commit_first`;
- `sw_list`, `sw_list_thr`, `sw_nodup`, `sw_grow`, `sw_only`, `failure_rate`.

## Caveats

- **8 trials per seed**, 24 instances per row, cannot certify a 1e-7 failure rate. The
  no-missed-pair claim rests on construction (exact S_A via the overflow list) plus 384
  small-scale and 144 full-scale (final) combined trials with 0 misses. The 1e-7 target itself is not
  shown.
- **Hash false accepts are emulated** with the true keys and real b-bit truncated hashes, as in
  jointdec. The SW plane-hash tests (<= 2^10 per decode attempt) compare against the truth, so
  the 2^-32 false-accept bound is analytic, not simulated. Over k NACK retries the bound is
  k·2^-32.
- **Inherited conventions:**
  - both parties know dA and dB;
  - the costlayer verdict ack (1 bit) is not counted;
  - the placement of h(D_A) (Alice's 64-bit set hash at the end) can add up to 1 uncounted
    message when Bob sent last;
  - averages cover successful trials, and detected failures carry no retry cost (there were none
    in the final runs).
- **Jointdec rows** use jointdec's own conventions: final message free, hash sized at 1e-7 per
  batch, CS cost-model first message. The combined rows charge the final message and use the
  stricter hash. The like-for-like comparison is therefore slightly unfavourable to combined.
- **SW setting selection.** The SW settings were tuned on seed 1001 only. The trade-off table on
  the evaluation instances is for reporting, and the recommended fewest-bytes setting is the one
  chosen before it.
- **Not run:** paper scale (n = 1M) and coupled matrices.
