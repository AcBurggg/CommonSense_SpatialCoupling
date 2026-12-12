# FP-DF: a 4-message two-way SetX protocol built on the one-bit sketch

*Layout (2026-11-23): code, Python tools and this note are in this folder; scripts and result files are in `runs/`, and `runs/INDEX.md` says which file holds which number. Commands are run from inside `runs/`, with the tools called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

Directory: `limit_study/twoway/fpdf/`. Simulator `fpdf.cpp` (the third version of the protocol; the two
earlier ones and a failed variant are not kept), design tool `de_mix.py` (density
evolution + LP for variables with different priors).
Everything here is simulator-level. Conventions as in `../archive/cf/cf2.cpp`: common = n, |A| = n + a,
|B| = n + b, limit LB = log2 C(|A|, a) + log2 C(|B|, b) (eq. (6) of the paper). **1 KB = 8000 bits**, as in
the paper and the earlier rounds.

## Idea

The one-bit sketch (`../../oneway/irr`) is by far the most efficient sketch in this study, but in the
two-way setting it cannot be decoded: an element of A \ B is unknown to Bob, so its column is
unstructured noise in every row it touches. The published protocol and rounds 1-4 of this study live
with that noise (counting sketches, many ping-pong rounds).

FP-DF makes the foreign elements *decodable* instead, and after that nobody has to decode a sketch
any more:

1. **Message 1 (A → B): one-bit sketch of fingerprint counts.** Every element is hashed to a fingerprint
   in [M], M = c·|A| (c = 6 … 12). Alice sends `H · Gray(count_A mod 4)`: two virtual bits per fingerprint
   value, one sparse binary matrix H with irregular column weights (columns are a hash of
   (value, bit)), plus |A| and a 64-bit hash of her Gray vector.
   Bob XORs his own sketch. For a value v where he holds o elements the possible events are
   * "up": Alice has o+1 (an element of A \ B landed on v), prior a/M;
   * "down": Alice has o−1 (one of his o elements is unique to him), prior o·b/|B|, only if o > 0.

   In the Gray code these two events flip *different* virtual bits, so one ordinary BP run (binary
   syndrome decoding, per-variable priors) returns the signed difference δ_v for every v.
   The entropy Bob has to resolve is  b·log2(e|B|/b) + a·log2(eM/a): his own unique elements at the
   one-way price, plus the fingerprints of Alice's unique elements. That second term is what the
   two-way setting costs, and it is paid once.
   Rare event (a²/2M per run: 0.6 at 1000 vs 1000 with c = 8, 6 at 10000 vs 10000): two elements of
   A \ B on one empty value flip the second Gray bit there, which is not a variable of the graph. It can
   only happen where the first bit was decoded as flipped, so whenever rows stay unsatisfied Bob adds the
   second bits of the values currently decoded as "up" and continues. This is repeated after every
   attempt. (Until the last revision it was done once, after the first failed run. If that run was a
   complete stall, its decisions were garbage, the right bit was never added, and then no amount of extra
   rows could finish the decode: that was behind the long tails of the earlier batches (runs of 8-16
   messages, "message 1 failed after the top-ups"); on the same seeds they are gone, see the
   before/after table in the results.)
   Small leftovers (a few unsatisfied rows, about ten wrong variables: 1 run in 48 with the KS mix,
   8 in 48 with S8 at η1 = 1.15, 1 in 3 at 10000 vs 10000) are solved by the elimination finish of `../../oneway/irr` (information-set decoding on the uncertain
   variables plus the light columns next to the unsatisfied rows; the hash of the Gray vector picks from
   the list, which is why that hash has 64 bits).
2. **Message 2 (B → A): no sketch, nothing to decode.** After message 1 Bob knows Alice's fingerprint
   counts *exactly* (count_A = count_B − δ), hence the list of values she occupies. He sends
   * the values with δ < 0 (she holds an element he lacks) as a subset of her occupied values, entropy
     coded: log2 C(#occupied, #named) + 16 bits. That is a·log2(e|A|/a): exactly the entropy of "which of
     Alice's elements are unique", with overhead factor 1.000. Where Alice holds a single element at a
     named value, that element is unique. Done.
   * *ties*: where she holds m ≥ 2 elements at a named value, the number of common ones (log2 m bits);
     all such buckets share ONE dense GF(2) syndrome of Bob's elements there
     (#unknowns − #buckets + 24 bits), which Alice solves by Gaussian elimination (really executed).
   * the list of his own *ambiguous* buckets (δ > 0 but he holds more elements there than δ, so he
     cannot tell which are unique), again as a subset of Alice's occupied values, plus a salt per bucket;
   * the *mismatch finder* (below).
3. **Message 3 (A → B):** for each ambiguous bucket a t-bit salted hash of each of her elements there
   (Bob chose the salt so that his candidates differ; t = ⌈log2 #candidates⌉), the fingerprints located
   by the mismatch finder with a 32-bit hash of *every* element she holds there, and the 64-bit hash of
   her result.
4. **Message 4 (B → A):** 64-bit hash of his result, plus, per located fingerprint, one bit per element
   of hers (which ones have no partner; at least 8 bits). A located fingerprint is settled from scratch:
   Bob compares her hashes with every element he holds there, whatever he had decided before.

A failed decode of message 1 is answered with a top-up request (rateless rows, +2 messages). Nothing
else in the protocol can stall. Three unique elements on one fingerprint are the one case the four
messages do not settle; with the repair pass (section "Repair pass" below) such a run ends after two
more messages instead of being repeated.

### Estimated difference sizes

Alice needs estimates of a and b for one thing only: the length of message 1. Bob does not use them.
Once message 1 is there he knows a − b = |A| − |B| exactly, and the fraction z of odd rows of the
difference sketch gives the number of flipped variables, F = −l·ln(1 − 2z)/(2·k̄) ≈ a + b, to about
±2.5 % at 1000 vs 1000 (`reest=1`, computed from the actual sketch). His priors are set from that. If the
decode fails he asks for rows up to η1 × (entropy at his estimate), in one message; a block of rows
gives an element at most one new row, so a large request is delivered as several 3 % blocks to keep the
ensemble. Options: `est_sigma` (lognormal error of Alice's estimates, independent for a and b),
`est_a`, `est_b` (bias), `margin` (Alice sizes for (1 + margin) × her estimates).

An underestimate costs more than the missing rows. Alice's sketch then has rows that are too dense for
the true sizes (the column weights are fixed, the rows are fewer), and the rows added later have the
same density, so "base + catch-up" is a worse code than a fresh sketch of the same total length. With
estimates 10 % too low one proportional catch-up is enough in 11 of 12 runs; with 20 % too low it takes
1 to 6 more top-ups (batch `e11`; its script is not kept, it was `e12.sh` with `top_slope=0`). Bob therefore asks for more than the proportional amount when the
shortfall is large: rows up to (η1 + `top_slope`·(shortfall − `top_dead`))·(entropy at his estimate),
shortfall = rows needed / rows received − 1, defaults 1.0 and 0.05 (batch `e12`, `runs/e12.sh`).

### Hidden pairs and the mismatch finder

An element of B \ A and an element of A \ B with the same fingerprint (and nothing else unusual there)
are invisible in message 1: the counts agree. Expected number: ab/M (0.83 for 1000 vs 1000 at c = 12).
Both parties would keep their element. Message 2 therefore carries **2t Reed-Solomon syndromes** over
GF(2^m) of a per-fingerprint content hash: G(v) = XOR of an m-bit hash over the presumed-common
elements with fingerprint v, locator X_v = v + 1, S_j = Σ_v G(v)·X_v^j, j < 2t. Alice subtracts her own
sums; what is left is the syndrome of a word with one non-zero symbol per mismatched fingerprint.
Berlekamp-Massey gives the locator polynomial and she finds its roots among the fingerprints she
occupies (really executed). Exact for up to t mismatches at 2·t·m bits; t is the smallest value with
P(Poisson(ab/M) > t) < 10^-4, m ∈ {20, 24, 28, 32} by M. For 1000 vs 1000: t = 6, m = 24, 288 bits.
More than t mismatches, or a locator that does not split over her fingerprints, is detected.

The finder also repairs the one wrong guess message 1 allows. Counts are sent mod 4, so a difference
of 2 is read as "two of Bob's elements are unique" when he holds two or more elements there, although
it can be two elements of Alice's (0.005 per run at c = 8, 0.03 at c = 4). Bob then drops two common
elements and Alice keeps two unique ones; the content hashes disagree at that fingerprint, the finder
locates it and the from-scratch comparison settles it. Before this was added, c = 4 lost 3 of 48 runs
at the final hash check (batch c5); with it 48/48 (batch e2).

### What the earlier versions did, and why they were replaced

* v1: message 2 = one-bit sketch keyed by element. Hidden pairs are noise for Alice's decoder: fails.
* v2: message 2 = one-bit sketch keyed by fingerprint where Alice holds one element (hidden pairs cancel)
  + a "mismatch finder" made of 32 sparse parity planes of a content hash. Works (batch b1: 44/48 at
  2.24× for 1000 vs 1000), but (i) the sketch pays a code overhead of ~1.19 on a part that needs none,
  and (ii) the plane finder is weak: a Monte Carlo (`finder_mc.py`) of its "≥ 8 of 32 planes intact" rule
  finds two hidden pairs in 81 % and three in 48 % of the cases at 711 bits (an LLR rule would give
  100 % / 92 %). The RS finder is exact up to t and smaller.
* Bucket-state keying: composite columns F(v) + Σ E'(e) decoded by BP, to fold the
  ambiguous buckets into the sketch. Fails 12/12: the hypotheses of one bucket share the F(v) rows and BP
  sits at the fixed point where all of them are on.
* v3 (this file): once Bob knows Alice's counts there is nothing left that needs a code.

## Why the cost is what it is

Per unique pair (one element on each side), bits, with L = log2(e·n/d):

    message 1:   η1 · (L_b + L_a + log2 c)        (one-bit sketch; η1 = code overhead)
    message 2:   L_a                              (designation at entropy)
                 + ambiguous buckets (≈ 1/c per pair, ≈ 12 bits to list + ≈ 3 bits to resolve each)
                 + finder (≈ 0.3 bits per pair at d = 1000)
    limit:       L_a + L_b

For a = b this is (3·L + log2 c)/(2·L) with ideal codes: the "decode-and-forward" structure of
`../archive/df/DF_NOTES.md` (Bob learns the fingerprints of Alice's unique elements and hands them back), but with
the efficient one-bit code and without rounds. For a ≪ b the L_a terms shrink and the cost approaches the
one-way cost. Message 1 is 70 % of the bytes and the only part with a code overhead.

Choice of c: a smaller c lowers the entropy per "up" event and the DE threshold of message 1, and raises
the number of ambiguous buckets (≈ d/c) and hidden pairs. In simulation the total is flat for
c ∈ [6, 12] (table below); c = 8 is marginally best.

Things that were analysed and do not help (details in `../ROUND5.md`):
* class-specific column weights for "up" and "down" variables: whether a value is a candidate for "down"
  depends on Bob's count there, which Alice does not know when she builds the sketch;
* a second fingerprint table / counting variants: same information, more overhead;
* replacing the salts and replies of the ambiguous buckets by one dense syndrome over the listed
  buckets: 0.03 KB (0.7 %). Not implemented.

### Why the list of ambiguous buckets stays

An ambiguous bucket is one bit of information (which of Bob's two elements there is unique) and costs
≈ 11 bits of list plus ≈ 3 bits of salt and reply: 0.21 KB in total, 5 % of the bytes at c = 8. The list
is also what keeps c at 6-8. Without it, c = 2-4 would be best (message 1 loses η1 bits per unique
element of Alice for every halving of c); from the measured parts the total would be ≈ 3.86 KB
(1.91×).

The obvious replacement is a dense syndrome in message 3 over *all* elements Alice presumes common:
Bob subtracts what he knows and solves for his ambiguous bits by elimination, ≈ 1.3 bits per bucket and
no list. It founders on the hidden pairs. A hidden pair and an ambiguous bucket are the same object,
two different elements on one fingerprint, so every syndrome that can see the one also sees the
other, and Bob faces errors at unknown places (hidden pairs) and one-bit unknowns at known places
(ambiguous buckets) in the same syndrome:

* an algebraic decoder (Reed-Solomon with erasures) pays one field symbol (≥ 17 bits) per known place,
  a binary BCH code ≈ 9 bits: no better than the list;
* elimination for the known places plus a search for the hidden pairs is exponential in their number
  (1.2 per run at c = 8, 2.5 at c = 4, 12 at 10000 vs 10000);
* locating the hidden pairs first (the finder in message 2) requires that Alice leaves the ambiguous
  buckets out, i.e. the list; moving the finder to message 3 with Bob as locator requires the
  ambiguity to be resolved first.

A list of groups of g fingerprints (11 − log2 g bits per bucket; syndrome and finder leave out whole
groups) trades bytes for runs in which a hidden pair falls into a listed group and costs two more
messages: about 2 % fewer bytes for 2 % of the runs at 6 messages. Not implemented.

## Code design for message 1

The variables have two priors (a/M for "up", ≈ b/|B| for "down"), so the mix of column weights is
designed with `de_mix.py classes=<count>:<flips>,<count>:<flips>`.
**The stability condition matters here**: λ2·c·Σ_j w_j·2√(p_j(1−p_j)) < 1. The one-way mixes (21 % weight-2
columns) violate it for these priors (value 1.5) and fail in simulation even with 50 % extra rows.

| mix | designed for | k̄/r | DE threshold / entropy |
|---|---|---|---|
| KS `2:0.1022,3:0.3345,5:0.2211,6:0.0878,8:0.0647,12:0.0470,16:0.0297,20:0.0550,30:0.0579` | 1000 vs 1000, c = 12 (first LP) | 0.67 | 1.122 at c = 12, 1.10 at c = 8, 1.092 at c = 6 |
| KA `2:0.0989,3:0.4343,5:0.1188,6:0.1183,8:0.0392,12:0.0854,16:0.0342,20:0.0065,30:0.0606,50:0.0037,100:0.0002` | 200 vs 2000, c = 48 (first LP) | 0.82 | 1.048 |
| S12 `2:0.1170,3:0.3562,6:0.2206,8:0.1510,16:0.0291,20:0.1122,30:0.0139` | 1000 vs 1000, c = 12, repaired LP | 0.65 | 1.080 |
| S8 `2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116` | c = 8, repaired LP | 0.67 | 1.067 |
| S6 `2:0.1428,3:0.3544,6:0.2136,8:0.1397,12:0.0004,16:0.0245,20:0.1100,30:0.0147` | c = 6, repaired LP | 0.68 | 1.068 |
| S8d `2:0.1309,3:0.3425,5:0.0297,6:0.1676,8:0.1384,12:0.0120,16:0.0693,20:0.0516,30:0.0394,50:0.0187` | c = 8, denser rows | 0.78 | 1.066 |

(The design-run logs `opt_sym*.log`, `opt_asym*.log` are not kept; the mixes and thresholds above are copied from them. The LP of `de_mix.py` had the defects described in
`../../oneway/irr/NOTES.md`: no lower bounds in the step, fixed row density. The "repaired LP" rows are
after the fix. Two design runs (`opt_sym12.log`, `opt_asym48.log`, not kept) started from an infeasible point and are not usable.)

**A lower threshold is not a better code at d = 1000.** S8 has a 3 % lower threshold than KS at c = 8,
and at d = 1000 it buys nothing: at η1 = 1.15 it needs a top-up in 3 of 48 runs (KS: 0) and the
elimination finish in 8 (KS: 1); at η1 = 1.13 the two are equal (4.04 KB, 4.3 messages). Its waterfall
is wider. At 10000 vs 10000 it pays off: η1 = 1.10 decodes 3 of 3 in one shot (1.92×).

Finite size. At d = 1000 the waterfall of message 1 sits ≈ 7 % above the DE threshold: with the KS mix at
c = 12 (threshold 1.122), η1 = 1.15 leaves about 1 trial in 8 in a true BP fixed point (≈ 1400 unsatisfied
rows, ≈ 900 wrong variables; 2500 more iterations do not move it, and the set of uncertain variables
that contains all errors has ≈ 700 K members, so no elimination finish applies). η1 = 1.20 decodes in one
shot in 97-100 % of the trials. The elimination finish of `../../oneway/irr` removes the *error floor*
there, but these are threshold stalls. A top-up of 4 % (+2 messages) repairs them.
(The 1 trial in 8 and the 1366 iterations of the stalled trial are in `runs/d1.jsonl` and `runs/d2.jsonl`, written by an
earlier copy of the simulator. The counts of rows and variables were terminal output; no result file is kept for them.)
(These c = 12 figures were measured before the extension was repeated after every attempt, which removes
part of such stalls. With the final protocol at c = 6 and 8, where the threshold is 1.09-1.10, η1 = 1.15
needs no top-up in 144 runs and η1 = 1.13 needs one in about one run of ten.)

## Results

All lines: common n elements, KB averaged over the runs of the batch (in the final batches every run is
exact, except where noted), "msgs" counts every message including the acknowledgement (4 = no top-up;
every top-up of message 1 adds 2). Every batch: 0 silent errors.
`python ../summ.py <file>.jsonl` (from `runs/`) prints the lines. Batches `f1`, `f3` (first two lines), `f4` and `c7` ran
the protocol exactly as described above; `f2`, the last two lines of `f3` and the `c1`-`c6` / `e*`
batches are earlier revisions and are kept for the comparison (of the `e*` batches only `e1`, `e2` and `e3` have a result file; the others are not kept).

### 1000 vs 1000 (n = 100000, LB 2.022 KB), difference sizes known

| c | η1 | mix | seed | exact | KB | × LB | msgs: mean {count} |
|---|---|---|---|---|---|---|---|
| 8 | 1.17 | KS | 35 | 48/48 | 4.129 | 2.042 | 4.00 {4: 48} |
| 8 | 1.15 | KS | 71 | 48/48 | **4.076** | **2.016** | **4.00** {4: 48} |
| 6 | 1.15 | KS | 37 | 48/48 | 4.086 | 2.021 | 4.00 {4: 48} |
| 8 | 1.13 | KS | 72 | 48/48 | 4.040 | 1.998 | 4.29 {4: 42, 6: 5, 8: 1} |
| 6 | 1.13 | KS | 73 | 48/48 | 4.037 | 1.997 | 4.12 {4: 45, 6: 3} |
| 8 | 1.15 | S8 | 61 | 48/48 | 4.088 | 2.022 | 4.12 {4: 45, 6: 3} |
| 8 | 1.13 | S8 | 74 | 48/48 | 4.039 | 1.998 | 4.33 {4: 43, 6: 3, 8: 1, 10: 1} |

So: **2.02× the limit in exactly 4 messages** (144 runs at η1 ≥ 1.15 with the KS mix, none needed a
top-up), or 2.00× if about one run in ten may take 6 messages. Sizes at c = 8, η1 = 1.15: message 1
2.756 KB, message 2 1.274 KB (designation 1.003, ties 0.032, list of ambiguous buckets 0.163, their
salts 0.029, mismatch finder 0.036, headers 0.012), message 3 0.035 KB, message 4 0.011 KB. Everything
that concerns Bob's ambiguous buckets (list, salts, replies) is 0.21 KB, 5 % of the total.

The elimination finish was used in 1 run of 48 in each KS batch at η1 ≥ 1.15 (0 at 1.13) and in 8 of 48
with S8 at η1 = 1.15: S8 leaves small leftovers more often, which the finish repairs, and it stalls
slightly more often (3 top-ups in 48 against 0). At d = 1000 the two mixes are equivalent in bytes.

What the last revision changed, on identical seeds:

| batch | before | after |
|---|---|---|
| c = 8, η1 = 1.17, seed 35 | 48/48, msgs {4: 47, 8: 1} (`c5`) | 48/48, {4: 48} |
| c = 6, η1 = 1.15, seed 37 | 48/48, {4: 47, 6: 1} (`c5`) | 48/48, {4: 48} |
| c = 8, η1 = 1.15, S8, seed 61 | 45/48, {4: 38, 6: 5, 7: 3, 8: 1, 10: 1} (`e3`) | 48/48, {4: 45, 6: 3} |
| c = 4, η1 = 1.15, seed 38 | 45/48, three wrong results caught by the final hash (`c5`) | 48/48 (`e2`, from-scratch resolution only) |
| c = 8, η1 = 1.17, estimates ±10 %, seed 51 | 47/48, mean 4.85, up to 16 messages (`runs/e1_v1.jsonl`, first line) | 48/48, mean 4.29, {4: 41, 6: 7} |

(The byte counts moved by +0.004 KB: the hash of the Gray vector in message 1 is 64 bits now.)

Earlier batches, other bucket factors (η1 = 1.20 unless noted, `c1`, `c3`, `c5`): c = 16: 4.239 KB,
c = 12: 4.217 / 4.199 KB (95/96), c = 12 at η1 = 1.17: 4.154 KB, c = 8: 4.191 KB, c = 6: 4.194 KB,
c = 4 at η1 = 1.15: 4.127 KB. The total is flat in c between 6 and 12; c = 4 gains nothing.
(The result files `c1`-`c5` are kept; their scripts and the simulator copies they ran are not, so they cannot be remade.)

### 1000 vs 1000, difference sizes estimated

Alice sizes message 1 from estimates with lognormal error σ = 0.1, independent for a and b
(`est_sigma=0.1`); "margin" is what she adds on top. The estimator is not charged (convention of
`../archive/cf`); with the parity-strata estimator of round 4 charged it is +0.216 KB and +1 message.
Batch `f4` (final catch-up rule); the last column is the same batch before that rule (`f2`).
(`runs/f4.jsonl`, written by `runs/f4a.sh`, `f4b.sh`, `f4c.sh`, `f4d.sh`. Their commands are the four of `f2.sh` and the last two of
`f3.sh` with the output `f4.jsonl`.)

| c | η1 | margin | seed | exact | KB | × LB | msgs: mean {count} | before: KB, msgs |
|---|---|---|---|---|---|---|---|---|
| 8 | 1.17 | 0 | 51 | 48/48 | 4.194 | 2.075 | 4.29 {4: 41, 6: 7} | 4.177, 4.29 {4: 41, 6: 7} |
| 8 | 1.17 | 5 % | 51 | 48/48 | 4.274 | 2.114 | 4.08 {4: 46, 6: 2} | 4.269, 4.08 {4: 46, 6: 2} |
| 8 | 1.17 | 10 % | 51 | 48/48 | 4.384 | 2.168 | 4.04 {4: 47, 6: 1} | 4.381, 4.04 {4: 47, 6: 1} |
| 6 | 1.15 | 5 % | 54 | 48/48 | 4.201 | 2.078 | 4.08 {4: 46, 6: 2} | 4.200, 4.21 {4: 46, 6: 1, 12: 1} |

The one 12-message run of `f2` (trial 41 of seed 54) is the case the catch-up rule was made for: Alice's
estimates were 830 and 775 for a true 1000 and 1000, message 1 had exactly the entropy, and after a
proportional catch-up to 1.165× the decode stalled completely until 1.255× (`e9`, `e10`, diagnostics, not kept: more BP
patience changes nothing). With the rule the same trial takes one catch-up (to 1.28×). Systematic
underestimates, 12 runs each, c = 6, η1 = 1.15 (`e11` before, `e12` after; terminal output only, no result file is
kept for this table; `runs/e12.sh` remakes the after column and the trial 41 line, `e12.sh` with `top_slope=0` the before column):

| Alice's estimates | catch-ups needed, before | after |
|---|---|---|
| 20 % too low | 1-6, mean 3.5; one run not decoded within 6 | one in 11 runs, two in 1 |
| 10 % too low | one in 11 runs, four in 1 | one in 11 runs, three in 1 |

### 200 vs 2000 (n = 100000, LB 2.034 KB), KA mix, c = 48

| η1 | sizes | seed | exact | KB | × LB | msgs: mean {count} |
|---|---|---|---|---|---|---|
| 1.15 | known | 21 | 24/24 | 2.899 | 1.425 | 4.00 {4: 24} |
| 1.10 | known | 22 | 24/24 | 2.805 | 1.379 | 4.25 {4: 21, 6: 3} |
| 1.15 | estimated ±10 %, margin 0 | 53 | 24/24 | 2.951 | 1.451 | 4.17 {4: 22, 6: 2} |
| 1.15 | estimated ±10 %, margin 10 % | 53 | 24/24 | 3.143 | 1.545 | 4.08 {4: 23, 6: 1} |

(Estimated sizes before the catch-up rule, last two lines of `f3.jsonl`: 2.941 KB, 4.17 messages and
3.136 KB, 4.08 messages.) Message sizes at η1 = 1.15: message 1 2.509 KB, message 2 0.364 KB, message 3
0.016 KB. Earlier batch `c2`: c = 24 costs 2.942 KB.

### 10000 vs 10000, common 1M (LB 20.24 KB), c = 8

| mix | η1 | seed | exact | KB | × LB | msgs: mean {count} | file |
|---|---|---|---|---|---|---|---|
| KS | 1.14 | 41 | 3/3 | 39.867 | 1.970 | 4.00 {4: 3} | `c4` (earlier revision) |
| S8 | 1.10 | 42 | 3/3 | 39.718 | 1.963 | 6.00 {4: 2, 10: 1} | `c6` (earlier revision) |
| S8 | 1.10 | 42 | 3/3 | **38.931** | **1.924** | 4.00 {4: 3} | `c7` |
| S8 | 1.12 | 44 | 3/3 | 39.333 | 1.944 | 4.00 {4: 3} | `c7` |
| S8 | 1.08 | 45 | 1/3 (message 1 decoded in 3/3; two runs flagged, see below) | 38.461 | 1.900 | 4.00 (the exact run) | `c7` |
| S8, with the repair pass | 1.08 | 45 | 6/6 (the first three are the trials of the line above) | 38.926 | 1.924 | 4.67 {4: 4, 6: 2} | `c9` |

The `c7` line at η1 = 1.10 repeats the seeds of `c6`: the run that took 10 messages there takes 4 now
(BP leaves 42 unsatisfied rows, the finish and the elimination finish clear them). Every run at this
scale ends with a few dozen unsatisfied rows after BP and is completed by the finishes. A trial takes
15-40 minutes, hence 3 per line: these lines show that the operating point works, not its failure rate.
At η1 = 1.08 message 1 still decoded in one shot in all three runs; two of them were flagged for a
reason that has nothing to do with η1 (next section).

### Triple coincidences

Three unique elements on one fingerprint are beyond what the four messages settle. Every such case is
detected (the tie syndrome has no solution, Bob's reply count is off, the finder cannot place a root,
or the final hashes differ) and the run is flagged. Without the repair pass of the next section it has
to be repeated with a new fingerprint seed; all batches above ran that way.
`coincidence_mc.py` draws only the fingerprints (no decoding) and applies the bucket logic; share of
flagged runs:

| case | c | flagged | message 1 / message 2 / ambiguous buckets / finder |
|---|---|---|---|
| 1000 vs 1000 | 8 | 0.24 % | 0.02 / 0.06 / 0.11 / 0.04 % |
| 1000 vs 1000 | 6 | 0.35 % | 0.03 / 0.14 / 0.14 / 0.04 % |
| 1000 vs 1000 | 4 | 1.0 % | 0.09 / 0.29 / 0.57 / 0.06 % |
| 200 vs 2000 | 48 | 0.01 % | |
| 10000 vs 10000 | 8 | 2.2 % | 0.24 / 0.76 / 0.94 / 0.30 % |

The classes: two unique elements of Alice and one of Bob on one value (Bob's syndrome for the tie
contains an element Alice does not have: no solution), one of Alice and two of Bob (the replies do not
give the announced count, or the final hash fails), three of Bob alone (the count 3 is read as −1 mod 4
and he names a value Alice does not occupy), three of Alice alone on an otherwise empty value (only
the second Gray bit flips, and it is not a variable there).

The rate grows like d/c² at a fixed difference rate. At 1000 vs 1000 it is negligible: about 1.4 flagged
runs were to be expected in the 528 symmetric runs of the final batches and none occurred. At 10000 vs
10000 it is 2 %. Both flagged runs of the η1 = 1.08 line are such cases: trial 1 has two unique elements
of Alice and one of Bob on one value, trial 2 three unique elements of Bob alone on one value (the replays
with diagnostics, `e13.sh` and `e14.sh`, are not kept). Two in three runs is bad luck, not a property of that line:
`hash_check.py` re-implements the simulator's id and fingerprint generation and finds a triple in 15 of
600 consecutive trial seeds (2.5 %), these two among them.

So the expected cost, repeats included, is the table value times 1.002 at 1000 vs 1000 and times 1.022
at 10000 vs 10000 (4.01 and 4.09 messages).

### Repair pass: settling these cases instead of repeating the run (`repair=1`, 2026-11-23)

Off by default, so every batch above is unchanged (`runs/regress.sh`). It was written for the fifty-day
Ethereum pair, where one fingerprint in a hundred carries a difference and a part of the instance has
about three triples; there a protocol that repeats the run on a triple never finishes. With `repair=1`
nothing in messages 2 to 4 aborts the run. What it adds, in the order of the protocol:

1. **One more decoding rule.** A count difference of 1 mod 4 at a value where Bob holds nothing is read
   as −3: Alice holds three elements there, all unique. (Without the option it is dropped as
   inconsistent.)
2. **Count check, in message 2.** Everything in message 2 is coded relative to the counts Bob believes
   Alice has (count_B − δ): the designation and the list are subsets of the values he believes she
   occupies, and a tie field has log2 m bits with m his belief. A δ that was read wrongly makes that
   picture wrong at one value. The cases: three of Bob's elements (+3 is read as −1), three of Alice's
   where Bob holds something (−3 read as +1), four on one side (read as 0), and two of Alice's where Bob
   holds two or more (−2 read as +2, the one wrong guess of the section on the finder). Bob adds 2·t_c
   Reed-Solomon syndromes of the counts he believes, S_j = Σ_v c(v)·X_v^j over the same field as the
   finder. Alice subtracts the sums of her true counts; Berlekamp-Massey and a root search over all M
   values give her the values where his belief is wrong, and the error value there (believed XOR true)
   tells her what he believes, so she can read the rest of the message. These values are *suspects*.
   t_c is the smallest t with P(Poisson(λ) > t) < 10^-4, at least 1, where λ = (a³ + b³)/(6M²) +
   (a⁴ + b⁴)/(24M³) + a²/(2M)·P(two or more common elements on a value) is the expected number of wrong
   counts (Bob's estimates). 1000 vs 1000: t_c = 1, 48 bits.
3. **A rule for named values with four or more elements.** A named value where Alice holds four or more
   elements, as Bob believes, is not read; both parties know these values, and they are suspects too
   ("type 2" in the code). Three unique elements of Bob's on one value always fall under the rule: he
   believes she holds one more than he does, which is at least four. So his three foreign elements never
   enter a tie syndrome, and neither party puts these values into the finder's sums.
4. **Tie groups.** The tie buckets are spread over several syndromes, one per 48 buckets (a hash of the
   value picks the group; `tie_groups` sets the number), each with its own 24 extra bits. Two unique
   elements of Alice's and one of Bob's on one value make that value's group unsolvable. Its buckets
   become suspects; the other groups are solved as before.
5. **Suspects are settled from scratch in messages 3 and 4,** like the fingerprints the finder locates:
   Alice sends a 32-bit hash of every element she holds there (a suspect only she knows of is named with
   log2 M bits), Bob answers with the "no partner" bits. An ambiguous bucket that is a suspect gets
   these hashes and no short ones.
6. **The finder skips the suspects.** The suspects of the rule are in neither party's sums. The others
   are in Bob's sums, since he does not know them. Alice removes them as erasures (modified syndromes
   T_j = Σ_i g_i·S_(j+i) with Γ(x) = Π(x + Y_l) = Σ g_i x^i over the suspects' locators Y_l), which
   costs one syndrome per suspect; the finder gets ⌈t_c/2⌉ more pairs for the wrong counts, and the
   buckets of a failed tie group have to fit into the margin its 10^-4 sizing leaves. If the erasures and
   the mismatches together exceed its size, it locates nothing and Alice says so in message 3.
7. **Second finder, in message 4, answered in messages 5 and 6.** Bob has Alice's result hash after
   message 3. If his own differs, something was settled wrongly and nobody saw it. The usual case is one
   element of Alice's and two of Bob's on one value: Bob lists the bucket as ambiguous expecting one
   unique element, and the short hash of her unique element matches one of his two. He then adds to
   message 4 a second set of 2·t_2 syndromes, built like the finder's but over the *final*
   presumed-common contents at all values, ambiguous buckets included, with a fresh content hash.
   t_2 = `rep_base` (16) + the ambiguous buckets whose count he saw was off + 2t if the first finder
   located nothing. Alice locates the mismatched values among the ones she occupies, and they are settled
   from scratch in message 5 (her 32-bit hashes, new result hash) and message 6 (his bits, new result
   hash). If the result hashes agree after message 3, nothing is added and the run ends after message 4.

Executed for real: both extra sets of syndromes, Berlekamp-Massey, the root searches, the erasure
removal and the elimination of every tie group. Replaced by the true membership, as before: the 32-bit
hash comparisons at suspects and located values, and the result hashes.

In a run where nothing is wrong the pass costs the count check (2·t_c·m + 8 bits), ⌈t_c/2⌉ more finder
pairs and 24 bits per tie group after the first.

Results (`runs/r1.sh` → `runs/r1.jsonl`, `runs/c9.sh` → `runs/c9.jsonl`; the fifty-day pair is in its own
section below):

| instance | pass | exact | KB | messages |
|---|---|---|---|---|
| dense test: 2000 vs 6000, 50,000 common, c = 3, KS, η1 = 1.40, seed 77 | off | 1/32 | | 31 flagged: 12 at message 2, 6 at the ambiguous buckets, 9 at the finder, 4 at the final check |
| the same 32 trials | on | 32/32 | 12.685 | 4 in 4 runs, 6 in 28 |
| 1000 vs 1000, the 48 trials of the headline line of `f1` (KS, η1 = 1.15, seed 71) | on | 48/48 | 4.096 = 2.026× | 4 in all 48 |
| 10000 vs 10000, S8, η1 = 1.08, seed 45: the three trials of the `c7` line and three more | on | 6/6 | 38.926 = 1.924× | 4 in 4 runs, 6 in 2 |

The dense test has about 3.5 triples per run (D³/6M² with D = 8000, M = 156,000), so nearly every run has
one; it is there to exercise the pass, not as an operating point. At 1000 vs 1000 no triple occurred in
the 48 trials, and the line shows what the pass costs when it has nothing to do: 4.096 KB against 4.076 KB
without it (+0.5 %).

At 10000 vs 10000 the two trials that the `c7` line lost are exact now. Trial 1 (two of Alice's and one
of Bob's on one value) loses its tie group; the 56 suspects use up the first finder as erasures, so it
locates nothing, and the second finder locates all 15 mismatches: 39.717 KB in 6 messages. Trial 2 (three of Bob's alone on one value) falls under the rule for four or more elements
and ends in 4 messages at 38.622 KB. Of the three new trials one needs the second finder for the same
reason as trial 1 (39.616 KB). A run without a triple costs 38.51 to 38.55 KB here. A trial took 31 to
76 minutes on one thread next to the fifty-day run.

## Ethereum shape: sparse differences (2026-11-18)

The paper tests Ethereum two-way only (§7.3, "a large-scale bidirectional SetX problem in essence"). Its
Table 1, newest snapshot A against the one a day older B: |A| = 292,222,740, |B| = 291,992,904,
|A \ B| = 570,128, |B \ A| = 340,292. Table 2: CommonSense 5.866 MB in 5 rounds, IBLT 48.59 MB. The limit
(eq. (6)) is 1.220 MB, so CommonSense is at 4.81× and IBLT at 39.8×. Differences are 500 to 850 times
rarer than entries; every batch above had 100 (or 50 / 500 in the asymmetric one).

Simulated here at 1/1000 of that size (common 291,653; unique 340 and 570; limit 1.218 KB) and at 1/100
(common 2,916,526; unique 3,403 and 5,701; limit 12.199 KB), with synthetic keys. Every key is hashed
before it is used, so only the sizes matter. Nothing was run on the real files (they are not on this
machine) and nothing at the full size.

### Who sends message 1: the party with the smaller set

In the cost model of "Why the cost is what it is" the sender's unique elements are paid twice (their
fingerprints in message 1, their designation in message 2) and the receiver's once. So the party with
*fewer* unique elements should send message 1, and that is the party with the smaller set
(a − b = |A| − |B|), which both know from the set sizes alone. Model at c = 8, η1 = 1.12, full size:
small set first 17.0 Mbit (1.75×), large set first 19.6 Mbit (2.0×). All runs below are "small first"
(`a=340 b=570`, `a=3403 b=5701`). The other order was not simulated.

With the larger set sending first (c = 8, classes 274493777:340292,2337781920:570128) the DE thresholds
are EA 1.120 (k 8.73) and EC 1.088 (k 10.53), against 1.057 and 1.032 with the smaller set first
(`python ../eth_thr.py large 8 "<EA>" "<EC>"`; the mixes are in the next table).

### Mixes for this shape

The mixes above are far off here, and the stability condition allows only about 7 % weight-2 columns
(13 % before). `eth_thr.py` (thresholds), `de_mix.py` (designs; the design scripts `eth_opt.sh`, `eth_opt2.sh` are not kept, the command is below the table; classes for c = 8:
274.7M "down" variables with 570,128 flips, 2,336M "up" variables with 340,292 flips; 11.79 bits of
entropy per flip). Rows hold 1,600 to 2,300 variables.

| mix | DE threshold / entropy | k̄ | note |
|---|---|---|---|
| KS / S8 / KA (the mixes used above) | 1.290 / 1.402 / 1.457 | 7.2 / 6.8 / 6.8 | not usable here |
| EA `2:0.0683,3:0.3176,6:0.2831,8:0.0790,12:0.0745,16:0.0819,30:0.0837,50:0.0119` | 1.057 | 8.7 | |
| EC `2:0.0667,3:0.3066,6:0.2874,8:0.0771,12:0.0287,16:0.1336,20:0.0023,30:0.0396,50:0.0477,100:0.0103` | 1.032 | 10.5 | |
| ED `2:0.0662,3:0.3034,6:0.2841,8:0.0754,12:0.0335,16:0.1269,30:0.0483,50:0.0353,100:0.0268` | 1.025 | 11.7 | not simulated |
| EG `2:0.0410,3:0.3485,6:0.2216,8:0.1583,16:0.0781,20:0.0847,50:0.0627,100:0.0051` (`stab=0.6`) | 1.036 | 10.3 | not simulated |
| **EH** `3:0.4101,6:0.1505,8:0.2203,16:0.0484,20:0.1046,50:0.0613,100:0.0047` (no weight 2) | 1.044 | 10.3 | used at 1/100 |
| lighter start (k̄ 6.6) | 1.135 | 6.6 | the LP keeps the row density of its start |
| c = 16 / c = 4 (designs `e`, `f`) | 1.038 / 1.029 | 10.0 / 10.3 | not simulated |

The two designs that were not simulated: c = 16 (design e)
`2:0.0632,3:0.2816,5:0.0178,6:0.3324,12:0.1167,16:0.0634,20:0.0361,30:0.0330,50:0.0557` (threshold 1.038,
k 9.97); c = 4 (design f) `2:0.0813,3:0.3144,6:0.2523,8:0.1216,16:0.0935,20:0.0688,50:0.0601,100:0.0079`
(threshold 1.029, k 10.26).

How the Ethereum-shape mixes were designed (c = 8, small set first):
`python ../de_mix.py opt 2,3,4,5,6,8,12,16,20,30,50,100 start="<mix>" classes=274683385:570128,2335943232:340292 iters=40`.
Starts: EA `2:0.065,3:0.34,6:0.25,8:0.11,12:0.05,16:0.09,30:0.065,50:0.03`;
EC `2:0.065,3:0.31,6:0.22,8:0.13,12:0.07,16:0.08,30:0.07,50:0.045,100:0.01`;
EG (stab=0.6) `2:0.04,3:0.33,6:0.29,8:0.08,12:0.03,16:0.135,30:0.04,50:0.045,100:0.01`;
EH `3:0.37,6:0.29,8:0.08,12:0.03,16:0.135,30:0.04,50:0.045,100:0.01` (no weight 2; the degree list of the
EH and EG runs is not recorded).

### Finding 1: undamped flooding BP oscillates on these rows; damping removes the "non-starts"

First runs at 1/1000 (`eth3`): with 30 % more rows than the entropy, far above the thresholds, 2 of 12
(EA) and 6 of 12 (EC) trials did not start at all (about 4,500 of 13,920 rows unsatisfied at the end,
more wrong variables than there are flips), and a failed trial took up to 25 minutes of top-ups and
restarts. The per-iteration trace (saved in `runs/eth_trace.txt`; the script that wrote it, `eth_tr.sh`, is not kept) shows a limit
cycle, not a lack of information:

    it  1 unsat 4442 hard  31 fp   3        it  9 unsat 4618 hard  22 fp   0
    it  2 unsat 3636 hard 167 fp  64        it 10 unsat 4550 hard 732 fp 566
    it  4 unsat 2669 hard 525 fp 257        it 11 unsat 5022 hard   0 fp   0
    it  6 unsat 2841 hard 939 fp 596        ... period 4 from here on

("hard" = variables decided as flipped, "fp" = wrongly so.) In one iteration hundreds of unflipped
variables switch on together, the rows they share are then over-corrected, and in the next iteration
everything switches off again. With `damp=0.5` (new variable-to-check message = half the old one plus
half the new one) the same trial decodes in 37 iterations. Same seeds, η1 = 1.30:

| mix | undamped (`eth3`) | damp = 0.5 (`eth5`) |
|---|---|---|
| EA, seed 111 | 12/12 exact, 2 non-starts, messages {4: 10, 6: 1, 8: 1}, 90 s | 12/12, {4: 12}, 53 s |
| EC, seed 112 | 9/12 exact, 6 non-starts, {4: 6, 6: 1, 7: 3, 8: 1, 10: 1}, 602 s | 12/12, {4: 12}, 34 s |

`damp` is off by default; with it off the simulator gives the same results as before (checked at the time against the source before it). The
same cure works one-way (`../../oneway/irr/NOTES.md`, n/d = 1001).

### Finding 2: weight-2 columns leave a wrong but consistent answer that top-ups do not repair

At 1/100 with damping, EA and EC at η1 = 1.15 both converged in under 100 iterations to **0 unsatisfied
rows with 5 wrong variables**, on the same instance (seed 201). The hash of Alice's Gray vector catches
it, but three top-ups did not change it. Cause: the weight-2 columns form a graph on the rows with mean
degree 2·f2·(variables/rows) ≈ 29 here (8 to 11 in the earlier batches), full of short loops; a loop with
flips on one side and unflipped variables of the likelier prior class on the other is a second
solution. Both mixes have the same weight-2 columns (the weight is a hash of the id), hence the same
answer. A top-up block gives a weight-2 column a new row with probability 6 %, so extra rows rarely
touch the loop. The fix is in the mix: EH has no weight-2 columns and its threshold is 1 % higher
(1.044 against 1.032-1.036). With EH the same instance is exact in 4 messages.

### Results, small set first, c = 8, damp = 0.5

1/1000 scale (d = 910; `eth5.jsonl`), 12 runs per line:

| mix | η1 | exact | KB | × limit | messages |
|---|---|---|---|---|---|
| EA / EC | 1.30 | 12/12, 12/12 | 2.429 | 1.994 | 4.00 {4: 12} both |
| EC | 1.20 | 12/12 | 2.295 | 1.884 | 4.00 {4: 12} |
| EA | 1.20 | 12/12 | 2.303 | 1.891 | 4.33 {4: 10, 6: 2} |
| EA | 1.15 | 11/12 (one not decoded within 3 top-ups) | 2.200 | 1.806 | 4.92 {4: 8, 6: 2, 7: 1, 8: 1} |

At d = 910 the waterfall is still about 15 % above the threshold (small leftovers, not non-starts).

1/100 scale (d = 9,104, 26M variables, 7 GB and 2 to 7 minutes per run with `omp=6`; `eth4.jsonl`), mix EH:

| mix | η1 | seeds | exact | KB | × limit | messages |
|---|---|---|---|---|---|---|
| EA, EC | 1.15 | 201 | 0/1 each: 0 unsatisfied rows, 5 wrong variables (finding 2) | | | |
| EH | 1.15 | 201, 211 | 5/5 | 21.707 | 1.780 | 4.00 {4: 5} |
| EH | 1.12 | 212 | 4/4 | 21.330 | 1.748 | 4.00 {4: 4} |
| **EH** | **1.10** | 213 | **4/4** | **21.007** | **1.722** | **4.00** {4: 4} |
| EH | 1.08 | 214 | 2/2 | 20.797 | 1.705 | 4.00 {4: 2} |

15 of 15 runs with EH (η1 from 1.08 to 1.15) are exact in exactly 4 messages. (The first attempt at this
scale, EA at η1 = 1.15 without damping, was stopped after 50 minutes without a result. A first batch at
η1 = 1.08 was stopped after 40 minutes: it shared the CPU with a batch that ran 12 OpenMP threads per
trial thread, a bug of the first `omp` build, fixed. The line above is the clean re-run, 5 to 7 minutes
per run.)

Per run at η1 = 1.10: message 1 14.74 KB, message 2 6.14 KB, message 3 0.11 KB; about 650 ambiguous
buckets; 90 to 105 BP iterations.

### What this says about the full size

* Scaled by 100, η1 = 1.10 is **2.10 MB** (1.72× the limit; η1 = 1.08: 2.08 MB, two runs) against CommonSense's 5.866 MB (4.81×) and
  IBLT's 48.59 MB: 2.8 times fewer bytes than CommonSense, in 4 messages against 5 rounds. This is an
  extrapolation from the 1/100 runs, not a measurement at full size.
* The honest way to run the full size is as 100 hash-partitioned parts: each part is an instance like
  the 1/100 runs, all four messages carry all parts, the bytes add up. Part sizes then fluctuate by
  about ±1.5 % around the mean, which Alice does not know exactly (a small margin; not simulated). If a
  part needs a top-up, the exchange for that part takes 6 messages. No top-up occurred in the 15 runs. That bounds the per-part rate only loosely (below
  about 18 % at 95 % confidence), so "all 100 parts in 4 messages" is not established.
* Compute: 100 parts × 3 to 4 minutes at η1 = 1.10 on this machine (6 cores, 7 GB), about 6 hours. As one piece,
  the instance has 2.6 billion variables and does not fit here.
* Triple coincidences (three unique elements on one fingerprint): D³/(6M²) ≈ 0.02 per full instance
  (estimate; `coincidence_mc.py` was not run for this shape), as in the 10000 vs 10000 runs.
* Sizes were known exactly in these runs. With estimated sizes the earlier batches cost about 3 % more
  bytes and 0.3 messages on average.

### Real data: the paper's one-day pair, in 128 parts (run started 2026-11-19)

Files from the authors' Google Drive folder: `state-22392874-sha256-sorted.txt` (19.56 GB, Alice, sends
message 1) and `state-22399992-sha256-sorted.txt` (19.58 GB, Bob), one key per line (`0x` + 64 hex digits,
sorted). The two snapshot files are not kept in this study; `eth_go.sh` reads them from the folder given as `SRC`. `eth_split.cpp` merges the two files in one pass and cuts them by the top 7 bits of the key into
128 parts (each a contiguous slice of both files; ids = 64-bit hash of the first 128 key bits; it refuses
unsorted input and skips duplicates). Totals found: 291,652,629 common, 340,292 only in 22392874, 570,128
only in 22399992. The differences equal Table 1 of the paper; each file has 17 entries more than Table 1
lists (291,992,921 and 292,222,757 lines). A part holds about 2.28M common entries, 2,660 and 4,450 unique.
`fpdf.cpp` reads a part with `keys=<file>`. Alice sizes every part from the totals divided by 128
(`est_a_abs`, `est_b_abs`): she cannot know the sizes of one part, which differ from the mean by about
±2 %; `margin=0.04` covers that. Every part: mix EH, c = 8, η1 = 1.10, damp = 0.5, up to 3 top-ups.
All parts travel in the same four messages; the bytes add up. Scripts: `runs/eth_go.sh` (split + run,
resumable), `runs/eth_real.sh`, `runs/eth_part.sh`, `eth_agg.py` (totals against the limit of the whole instance),
`eth_gentest.py`, `runs/eth_test.sh` (pipeline test on generated files). Results: `runs/eth_real.jsonl` (one line
per part, field `part`) and `runs/eth_real_parts.txt` (part sizes); from inside `runs/` the totals are printed by
`python ../eth_agg.py eth_real_parts.txt eth_real.jsonl`.

**Result (finished 2026-11-19, one try per part, no part re-run):**

| | bytes | × limit (1.2201 MB) | messages |
|---|---|---|---|
| FP-DF, 128 parts | **2.158 MB** | **1.769** | **4** |
| CommonSense (paper, Table 2) | 5.866 MB | 4.81 | 5 rounds |
| IBLT (paper, Table 2) | 48.59 MB | 39.8 | |

* 128 of 128 parts exact. Every part took 4 messages, and none needed a top-up, a re-try, or a flag.
  Nothing went wrong silently: there were no hidden or false decodes.
* Bytes per part: 16.68 to 17.04 KB, mean 16.86 KB. The spread comes from the ±2 % size variation, since
  Alice only knows the mean part size.
* Split by message:
  * message 1 (sketches): 1526.2 KB;
  * message 2: 618.4 KB;
  * message 3: 12.0 KB;
  * message 4: 1.4 KB.
* The limit of the whole instance (1.2201 MB) and the sum of the part limits (1.2198 MB) agree to 0.03 %,
  so cutting into parts costs nothing measurable against eq. (6).
* The 1.769× matches the 1/100-shape simulation at η1 = 1.10 (1.722× with known sizes). The extra ~3 % is
  the price of estimated sizes, as in the earlier batches.
* Time: the split took 6 minutes. The parts ran from 01:40 to 05:46 (4.1 h, 2 jobs × 3 threads), using
  8.2 CPU hours in total and 132 to 590 s per part.
* Simulator level: both parties run in one process, and bytes are counted from the encoded messages. The
  paper's `two_party` binary was not rebuilt or run.

### Real data: the paper's fifty-day pair, in 128 parts (2026-11-23)

The paper's second Ethereum group is SetX(A, C): the newest snapshot against the one of March 11, 2025,
"more than fifty days" older. Its Table 1 lists |C| = 280,973,256, |C \ A| = 5,636,348 and
|A \ C| = 16,885,832; Table 2 gives CommonSense 118.1 MB in 5 rounds and IBLT 1.192 GB. File
`state-22020359-sha256-sorted.txt` (18.83 GB) from the same Drive folder, against
`state-22399992-sha256-sorted.txt`. The split (`eth_split`, 6 minutes) finds 275,336,923 common entries,
5,636,348 only in 22020359 and 16,885,834 only in 22399992 (two more than Table 1; the files have 15 and
17 lines more than Table 1 lists). The limit of eq. (6) for these sizes is 16.617 MB, so CommonSense is
at 7.11× and IBLT at 71.7×.

Alice is 22020359, the side with fewer unique elements, and sends message 1. A part holds about 2.15M
common entries, 44,000 unique to Alice and 132,000 unique to Bob. Three things differ from the one-day
pair, all because differences are 25 times denser here (one fingerprint in a hundred carries one):

* **Triples.** D³/(6M²) gives about 3 triple coincidences per part and about 380 in the whole instance,
  against 0.02 for the one-day pair. The run uses the repair pass (`repair=1`).
* **Second Gray bits.** Two of Alice's unique elements share an empty fingerprint about 54 times per part
  (a²/2M). The first BP run therefore always ends on a plateau of a few hundred unsatisfied rows, the
  second bits of the values decoded as "up" are added (about 39,000 variables), and BP continues.
  `giveup=30` ends the plateau after 30 iterations instead of 60.
* **The code of message 1.** The mix EH of the one-day pair has its threshold at 1.35 for this shape
  (`de_mix.py thr`, classes 273990000:16900000 and 2247200000:5600000). Two designs with
  `de_mix.py opt` and these classes:

  | name | mix | k̄ | design value |
  |---|---|---|---|
  | F1 | 2:0.2060, 3:0.3926, 7:0.2510, 8:0.0097, 16:0.0264, 20:0.0645, 40:0.0072, 50:0.0252, 100:0.0057, 150:0.0118 | 9.02 | 1.0105 |
  | N3 | 3:0.6791, 8:0.1124, 12:0.1293, 30:0.0279, 40:0.0313, 100:0.0128, 150:0.0073 | 8.95 | 1.036 |

  F1 starts from the one-way table mix for n/d = 101 and keeps weight-2 columns; N3 was designed over
  the weights 3 to 150 only. At 1/1000 of the size (common 275,300, unique 5,600 and 16,900, c = 8, damp
  0.5, four runs on the same seeds) F1 at η1 = 1.12 needs a cold restart and the elimination finish in 3
  of 4 runs (170 to 467 iterations), which is finding 2 again: weight-2 columns leave a few wrong
  variables that BP is sure of. N3 at the same η1 decodes all four in 124 to 134 iterations with no
  restart and no finish, and at η1 = 1.09 in 148 to 164. One real part with F1 at η1 = 1.10 was stopped
  after 37 minutes without a result; with N3 it took 9 minutes (113 iterations). The run uses N3: at a
  given η1 the bytes are the same, and the lower design value of F1 buys nothing that the decoder can
  use here. (The design logs and these probes are not kept.)

Every part: mix N3, c = 8, η1 = 1.10, damp = 0.5, giveup = 30, repair = 1, up to 3 top-ups, margin 1 %
(part sizes differ from the mean by about ±0.5 %). Script `runs/eth_go_50d.sh`, which calls `eth_go.sh`
with these options; results `runs/eth_50d.jsonl` and `runs/eth_50d_parts.txt`, totals from inside
`runs/` with `python ../eth_agg.py eth_50d_parts.txt eth_50d.jsonl`.

**Result (2026-11-23, one try per part, no part re-run):**

| | bytes | × limit (16.617 MB) | messages |
|---|---|---|---|
| FP-DF with the repair pass, 128 parts | **29.084 MB** | **1.750** | **6** |
| CommonSense (paper, Table 2) | 118.1 MB | 7.11 | 5 rounds |
| IBLT (paper, Table 2) | 1.192 GB | 71.7 | |

* 128 of 128 parts exact, with no top-up and no flag. Nothing went wrong silently.
* 29 parts ended after 4 messages; 99 needed the second finder and took 6. All parts travel in the same
  messages, so the exchange as a whole takes 6.
* What the repair pass did: 4,831 suspects were settled from scratch (wrong counts, named values with
  four or more elements, buckets of tie groups that could not be solved). The first finder located 41,160
  values, hidden pairs for the most part. The second finder located 875: between 1 and 5 in each of 97
  parts (175 together), and all 352 and 348 mismatches of parts 58 and 62. In those two parts two tie
  groups had failed, their buckets used up the margin of the first finder as erasures, and it located
  nothing. They cost 233.6 and 235.1 KB, 3 % more than the others.
* Bytes per part: 226.2 to 235.1 KB, mean 227.2 KB.
* Split by message:
  * message 1 (sketches): 20,338.9 KB, 70 % of the total;
  * message 2: 8,018.7 KB, of which the list of ambiguous buckets is 2,061.2 KB;
  * message 3: 647.4 KB;
  * message 4: 69.6 KB;
  * messages 5 and 6: 9.3 KB.
* BP took 105 to 280 iterations per part, 114 on average. Three parts needed the cold restart, none a
  top-up or the elimination finish.
* The limit of the whole instance (16.6167 MB) and the sum of the part limits (16.6164 MB) agree.
* Against the true two-way limit of this instance, 1.190× eq. (6) (`../theory/NOTES.md`), the run is at
  1.47×.
* Time: the split took 6 minutes. The parts ran from 05:20 to 12:47 (7.4 h, 2 jobs × 6 threads), 191 to
  951 s per part. The paper gives roughly 165 minutes for CommonSense and 48.5 for IBLT on this pair
  (its section 7.3, its own machines).
* Simulator level, as for the one-day pair.

## What is modelled, not executed

* Alice's estimates of a and b are the true values times `est`·`est_a` and `est`·`est_b`, with an optional
  lognormal error (`est_sigma`); no estimator is run. Bob's re-estimate is computed from the sketch.
* Where a hash picks one of several candidates (finish list of the BP decoder, elimination finish), the
  simulator takes the true one if it is in the list a real decoder would go through (for the elimination
  finish: the base solution, then one, two or three free columns flipped; up to ~10^6 candidates, which
  is why that hash has 64 bits); the candidates are not hashed one by one. The hash bits are charged.
* The designation in message 2 and the list of ambiguous buckets are charged at log2 C(·,·) + 16 bits
  each (an enumerative or arithmetic coder reaches that within a few bits); no coder is run.
* No real hash of a Gray vector / set is computed; equality with the truth stands in for the 32/64-bit
  checks.
* The designation is charged as a subset of the values Bob believes Alice occupies. Where his belief is
  off by four (three of his unique elements alone on one value) a real subset code would not decode;
  that is the "finder" class of the triple coincidences, and the simulator flags it there. With
  `repair=1` the count check gives Alice the values where his belief is wrong and what he believes
  there, so both read the designation against the same list.
* With `repair=1`, a suspect and a value located by either finder are settled by the true membership,
  like the located values before; the 32-bit hashes and the "no partner" bits are charged.
* Executed for real: BP on the actual sparse matrix, the Gaussian elimination of the tie syndrome,
  the RS syndromes, Berlekamp-Massey and the root search, the salted bucket hashes; with `repair=1`
  also the count check, the erasure removal and the second finder.

## Files

All scripts and result files are in `runs/`; `runs/INDEX.md` gives, for each number above, the result file
and the script behind it. Development runs, logs and duplicates were removed on 2026-11-23; their
outcomes are in the text above.

Code: `fpdf.cpp` (v3, final; options added for the Ethereum shape: `damp`, `omp` = threads inside one BP
run, built with `-fopenmp` by `build.sh`; the repair pass is the option `repair`), `eth_split.cpp` (cuts
the two snapshot files into parts).

Runners (in `runs/`): `build.sh`, `run.sh` (generic runner: `run.sh <out.jsonl> key=value …`), `ethrun.sh`
(the same for the Ethereum shape; one stderr line per trial goes to a `.err` file, those files are not kept),
`regress.sh` + `regress_expected.txt` (a fixed reference set; the `f1`, `f3`, `c7` batches ran from an
earlier copy of the source, whose known-size results `fpdf.cpp` reproduces exactly).

Results and the scripts that wrote them (in `runs/`):
* final batches: `f1a.sh`, `f1b.sh` → `f1.jsonl` (sizes known); `f3.sh` → `f3.jsonl` (asymmetric);
  `f4a.sh`, `f4b.sh`, `f4c.sh`, `f4d.sh` → `f4.jsonl` (estimated sizes; their commands are the four of `f2.sh` and
  the last two of `f3.sh` with the output `f4.jsonl`, run after the catch-up rule; `f4d.sh` is the second line
  of `f4c.sh`, run in parallel); `c7.sh`, `c8.sh` → `c7.jsonl`
  (10000 vs 10000; `c8.sh` also writes into `c7.jsonl`);
* earlier revisions: `f2.sh` → `f2.jsonl` and the last two lines of `f3.jsonl` (estimated sizes before the
  catch-up rule; `f3b.sh` is the last line of `f3.sh`, run in parallel); `e1_v0.jsonl`, `e1_v1.jsonl`
  (estimated sizes before the catch-up rule, c = 8, seed 51; the first line of `e1_v1.jsonl` is the
  'before' cell above, `e1_v0.jsonl` an earlier run of that line; their script `e1.sh` is not kept); `e2.sh` → `e2.jsonl` (c = 4 after the from-scratch resolution); `c6.jsonl` and `e3.jsonl`
  (earlier revisions of the first `c7` line and of the S8 lines of `f1`, same seeds; their scripts are not kept,
  `c7.sh` and `f1b.sh` run the final versions);
* from earlier copies of the simulator, which are not kept, so these files cannot be remade: `c1`-`c5.jsonl`
  (they record KB with 8192 bits, which `summ.py` converts), `b1.jsonl` (v2 reference), `d1.jsonl`, `d2.jsonl`
  (stalls at c = 12);
* Ethereum shape: `eth3.sh` → `eth3.jsonl` (1/1000, undamped), `eth5.sh`, `eth5a.sh` → `eth5.jsonl`
  (1/1000, damped), `eth4.sh`, `eth6.sh` → `eth4.jsonl` (1/100), `eth_trace.txt` (per-iteration trace);
  `h1.sh` → `h1.jsonl` (damping at 1000 vs 1000);
* real data: `eth_go.sh`, `eth_real.sh`, `eth_part.sh` → `eth_real.jsonl`, `eth_real_parts.txt` (one-day
  pair); `eth_go_50d.sh` (calls `eth_go.sh`) → `eth_50d.jsonl`, `eth_50d_parts.txt` (fifty-day pair);
  `eth_test.sh` (pipeline test on generated files);
* repair pass: `r1.sh` → `r1.jsonl` (dense test without and with it; 1000 vs 1000 with it), `c9.sh` →
  `c9.jsonl` (10000 vs 10000 with it);
* `e12.sh` (systematic underestimates after the catch-up rule; prints to the terminal only).

Tools (in this folder, run from `runs/` as `python ../<tool>.py`): `summ.py` (table from jsonl, converts files
written before the KB fix), `de_mix.py` (mix design), `eth_thr.py` (DE thresholds at the Ethereum shape),
`eth_table.py` (table of the Ethereum-shape batches), `eth_agg.py` (totals of the real-data run),
`eth_gentest.py` (generated test files), `finder_mc.py` (v2 plane finder), `coincidence_mc.py`,
`hash_check.py` (triple coincidences).

Not kept: the design runs (`opt_*.log`, `eth_opt.sh`, `eth_opt2.sh`, `thr_eth_large.log`; their mixes, thresholds and
commands are in the text above), the diagnostic and development scripts (not kept: `e1.sh`, `e9`-`e11`, `e13`, `e14`, `t*.sh`, `dbg1.sh`, `eth_dbg.sh`),
the process helpers and `eth1.sh`, `eth2.sh` (not kept; stopped without results: old mixes below their thresholds,
undamped stalls).
