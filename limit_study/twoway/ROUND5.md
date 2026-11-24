# Round 5: two-way SetX from one-bit sketches (FP-DF and CF)

*Layout (2026-11-23): FP-DF is in `fpdf/` (code and notes there, scripts and results in `fpdf/runs/`, guide `fpdf/runs/INDEX.md`); the other attempts of this round are under `archive/` (`archive/df`, `archive/cf`, `archive/c2f`, `archive/verify`, `archive/round4`), each with code and notes at the top and scripts and results in `runs/` (`archive/verify` holds its script and results directly). Commands are run from inside a `runs/` folder, with the tools of that folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

Setting as in the earlier rounds: common n = 100000; symmetric 1000 vs 1000 (LB 2.02 KB / 1.97 KB with
this round's convention |A| = n + a), asymmetric 200 vs 2000. Reference points from round 4
(`archive/ROUND4.md`, re-verified on fresh seeds in `archive/verify/verify_df.jsonl`, written by `archive/verify/verify_df.sh`): symmetric 5.06-5.09 KB in 7.75-8.1
messages, asymmetric 3.19-3.20 KB.

## Why the ping-pong is stuck near 2.5×

(Details: `archive/df/DF_NOTES.md`.) In a linear-sketch protocol the receiver has to explain every row. The
sender's unique elements, unknown to the receiver, hit k rows each, so the receiver pays for a
description of that noise (a·k·log2(e·l/(k·a)) bits in the counting sketch), and the same elements have
to be described again when they are reported back. Re-sizing later messages does not help (each miss
is paid k times), irregular column weights do not help (cost ∝ average weight at fixed load), and a
binary sketch of raw elements cannot tolerate that noise at all.

Two ways out, both built on the one-bit sketch of `../oneway/irr` (≈ 1.07-1.19× its limit):

* **CF, coarse-to-fine** (`archive/cf/`): exchange bucket counts first, so both parties learn which buckets hold
  whose surplus; then each bucket is decoded by exactly one party from a clean one-way sketch. The noise
  is paid at bucket resolution only. Cost per unique pair with ideal codes ≈ 4·log2(e·c1) +
  2·log2(n/(c1·d)), divided by (1 − 1/c1) for the buckets that hold a surplus of both parties and go to
  the next level; minimum ≈ 1.72× LB at c1 ≈ 10. Needs about one message per level plus three.
* **FP-DF, fingerprint decode-and-forward** (`fpdf/`): make the foreign elements decodable. Message 1
  is a one-bit sketch of *fingerprint counts* (fingerprints in [c·n]); the receiver decodes his own
  unique elements and the fingerprints of the sender's unique elements in one BP run. Everything after
  that is a clean one-way problem. Cost per unique pair with ideal codes ≈ 3·L + log2 c against the
  limit 2·L (L = log2(e·n/d)), i.e. ≈ 1.5× + log2(c)/(2L) ≈ 1.72× at c = 12. Exactly 4 messages
  (3 + acknowledgement), independent of the instance.

With ideal codes both sit at about 1.7×; they differ in code overhead and in the number of messages.
A hybrid (coarse counts, then one sketch for the other party's unique elements, then one for one's own)
has the same count: the party that sends a fine sketch has to know which buckets to leave out, and that
information costs what the second coarse pass costs.

## What was built

* `fpdf/` (FP-DF, version 3; details and negative results in `fpdf/NOTES.md`). After message 1 Bob knows
  Alice's fingerprint counts exactly, so message 2 needs no sketch at all: he names the fingerprints
  where she holds an element he lacks as an entropy-coded subset of her occupied fingerprints
  (overhead factor 1.000 on that part), adds one small dense syndrome for the buckets where she holds
  several elements, the list of his own ambiguous buckets, and 2t Reed-Solomon syndromes that locate
  "hidden pairs" (one unique element on each side with the same fingerprint, invisible to the counts).
  Message 3 answers the ambiguous buckets, message 4 is the acknowledgement. The only code in the
  protocol is the one-bit sketch of message 1.
* `archive/cf/` (CF, by a subagent; `archive/cf/NOTES.md`): coarse counts as bit-plane syndromes, then one clean one-way
  sketch per party and level; every modelled piece replaced by a real message.
* `archive/df/` (by a subagent; `archive/df/NOTES.md`): decode-and-forward on top of round 4's counting sketch.

## Results

1 KB = 8000 bits. LB = log2 C(|A|, a) + log2 C(|B|, b). "msgs" counts every message, including the
first and the final acknowledgement. All runs: 0 silent errors (a wrong result is always caught by the
final 64-bit hashes; such runs are counted as failures).

### Difference sizes known (the "flattering" convention of rounds 1-4)

| case | protocol | exact | KB | × LB | msgs (mean) |
|---|---|---|---|---|---|
| 1000 vs 1000 (LB 2.022) | round 4 (`archive/ROUND4.md`) | 16/16 | 5.06 | 2.50 | 7.75 |
| | DF, re-run here (`archive/verify/verify5_df.jsonl`) | 15/16 | 5.26 | 2.60 | 5.7 |
| | CF, exact estimates (`archive/cf/NOTES.md`) | 48/48 | 4.546 | 2.25 | 6.96 |
| | **FP-DF**, c = 8, η1 = 1.17 (seed 35) | 48/48 | 4.129 | 2.04 | 4.00 |
| | **FP-DF**, c = 8, η1 = 1.15 (seed 71) | 48/48 | **4.076** | **2.02** | **4.00** |
| | **FP-DF**, c = 6, η1 = 1.15 (seed 37) | 48/48 | 4.086 | 2.02 | 4.00 |
| | **FP-DF**, c = 6, η1 = 1.13 (seed 73) | 48/48 | 4.037 | 2.00 | 4.12 |
| | **FP-DF**, c = 8, η1 = 1.13 (seed 72) | 48/48 | 4.040 | 2.00 | 4.29 |
| 200 vs 2000 (LB 2.034) | round 4 | 16/16 | 3.20 | 1.57 | 7.4 |
| | DF, re-run here | 15/16 | 3.10 | 1.52 | 8.5 |
| | CF | 48/48 | 4.52 | 2.22 | 7.06 |
| | **FP-DF**, c = 48, η1 = 1.15 (seed 21) | 24/24 | **2.899** | **1.43** | **4.00** |
| | **FP-DF**, c = 48, η1 = 1.10 (seed 22) | 24/24 | 2.805 | 1.38 | 4.25 |
| 10000 vs 10000, common 1M (LB 20.24) | CF | 6/6 | 43.15 | 2.13 | 8.17 |
| | FP-DF, mix KS, η1 = 1.14 (seed 41, earlier revision) | 3/3 | 39.87 | 1.97 | 4.00 |
| | **FP-DF**, mix S8, η1 = 1.10 (seed 42) | 3/3 | **38.93** | **1.92** | **4.00** |
| | **FP-DF**, mix S8, η1 = 1.12 (seed 44) | 3/3 | 39.33 | 1.94 | 4.00 |

The FP-DF lines are the final protocol (`fpdf/runs/f1.jsonl`, `fpdf/runs/f3.jsonl`, `fpdf/runs/c7.jsonl`): in the 144 runs at
η1 ≥ 1.15 with the standard mix not one needed a top-up, i.e. all of them took exactly 4 messages. At
η1 = 1.13 the cost is 2.00× and about one run in ten takes 6 messages (one in 96 took 8).

Message sizes of FP-DF at 1000 vs 1000, c = 8, η1 = 1.15: message 1 2.756 KB, message 2 1.274 KB,
message 3 0.035 KB, message 4 0.011 KB. With an ideal code in message 1 the total would be 3.72 KB
(1.84×); the structural part (Bob learns the fingerprints of Alice's unique elements and hands them
back) is 1.5× + log2(c)/(2L) = 1.68×, the code overhead of message 1 at d = 1000 adds 0.36 KB, and
Bob's ambiguous buckets (two of his elements on one fingerprint, one of them unique: list, salts and
replies) add 0.21 KB.

Bucket factor c (earlier batches `fpdf/runs/c1`, `c3`, `c5.jsonl`, from simulator copies that are not kept): 4.19-4.24 KB for c = 6 … 16 at η1 = 1.20; lower η1 works for
smaller c (DE threshold 1.12 at c = 12, 1.09 at c = 6). c = 4 needs the from-scratch resolution of
located fingerprints described in `fpdf/NOTES.md` (48/48 with it, 45/48 without) and gains nothing
(4.127 KB).

### Difference sizes estimated

Rounds 1-4 call a run "honest" when the difference sizes are estimated. CF's convention: both parties
start from estimates with ±10 % error (lognormal, independent for a and b), the estimator itself is not
charged. Round 4 and DF charge a pre-message with a parity-strata estimator (0.216 KB, 10-14 % rms).

FP-DF needs the estimates only once: Alice sizes message 1 with them. Bob does not use them at all: he
knows a − b = |A| − |B| exactly, and the fraction of odd rows of the difference sketch gives him a + b
to ±2.5 % (`reest=1`, really computed), so his priors are right; if message 1 turns out too short he
asks for the missing rows in one request (one extra round trip).

| case | protocol and convention | exact | KB | × LB | msgs (mean) |
|---|---|---|---|---|---|
| 1000 vs 1000 | round 4, estimator charged (`archive/ROUND4.md`, re-verified) | 16 runs | 5.64 | 2.79 | ≈ 10 |
| | DF, estimator charged, re-run here | 16/16 after 2 retries | 6.29 | 3.11 | 9.5 |
| | CF, estimates ±10 %, estimator not charged (`archive/cf/NOTES.md`) | as reported | 4.531 | 2.24 | 7.44 |
| | **FP-DF**, estimates ±10 %, no margin | 48/48 | **4.194** | **2.07** | **4.29** (max 6) |
| | **FP-DF**, estimates ±10 %, 5 % margin | 48/48 | 4.274 | 2.11 | 4.08 (max 6) |
| | **FP-DF**, estimates ±10 %, 10 % margin | 48/48 | 4.384 | 2.17 | 4.04 (max 6) |
| | FP-DF, no margin, estimator charged like round 4 (+0.216 KB, +1 message) | | 4.410 | 2.18 | 5.29 |
| 200 vs 2000 | round 3 point / round 4 mix, estimator charged (`archive/TWOWAY_REPORT.md`) | 16 runs | 3.91 / 3.99 | 1.93 / 1.97 | |
| | DF, estimator charged, re-run here | 16/16 after 3 retries | 4.20 | 2.06 | 18.6 |
| | **FP-DF**, estimates ±10 %, no margin | 24/24 | **2.951** | **1.45** | **4.17** (max 6) |
| | **FP-DF**, estimates ±10 %, 10 % margin | 24/24 | 3.143 | 1.55 | 4.08 (max 6) |

(`fpdf/runs/f4.jsonl`, written by `fpdf/runs/f4a.sh`, `fpdf/runs/f4b.sh`, `fpdf/runs/f4c.sh` and `fpdf/runs/f4d.sh`, which repeat the commands of `fpdf/runs/f2.sh` and the last two of `fpdf/runs/f3.sh` after the catch-up rule; c = 8, η1 = 1.17 for 1000 vs 1000, c = 48, η1 = 1.15 for 200 vs 2000; seeds 51, 53.)
In the FP-DF lines every message is counted, a failed first decode included: it costs one request and
one catch-up message, and no run needed more than the number shown.

An underestimate costs more than the missing rows: the sketch was built for fewer differences, its rows
are too dense for the true sizes, and the rows sent later inherit that. Bob therefore asks for more
than the proportional amount when the shortfall is large (`fpdf/NOTES.md`, batches `e11`, `e12`; terminal output only, no result file kept, `fpdf/runs/e12.sh` remakes it). Before
that rule one run in 192 took 12 messages (estimates 20 % low); the lines above are with it.

### Triple coincidences

Three unique elements on one fingerprint are detected but not settled by the four messages; the run is
flagged and has to be repeated with a new fingerprint seed. From the fingerprint statistics
(`fpdf/coincidence_mc.py`): 0.24 % of the runs at 1000 vs 1000 with c = 8 (0.35 % at c = 6), 0.01 % at
200 vs 2000, 2.2 % at 10000 vs 10000; the rate grows like d/c². None occurred in the 528 symmetric
runs of the final batches at d = 1000 (1.4 expected). At 10000 vs 10000 two of the three runs of the
η1 = 1.08 line were such cases (bad luck: `fpdf/hash_check.py` finds them in 2.5 % of 600 trial seeds),
which is why that line is not in the table: its one exact run cost 38.46 KB (1.90×), and message 1
decoded in one shot in all three. Expected cost with repeats: the table values times 1.002 (d = 1000)
and 1.022 (d = 10000). (Since 2026-11-23 a repair pass settles these cases in two more messages instead
of repeating the run; see "Added 2026-11-23" at the end. The numbers of this file are without it.)

### Ethereum shape: differences 500 to 850 times rarer than entries (2026-11-18)

The paper's Ethereum test (§7.3) is two-way: 292.2M against 292.0M entries, 570,128 and 340,292 unique,
CommonSense 5.866 MB in 5 rounds (4.81× the limit of 1.220 MB), IBLT 48.59 MB. FP-DF was run at 1/1000
and 1/100 of that size with synthetic keys (`fpdf/NOTES.md`, "Ethereum shape"); the real files are not on
this machine and nothing was run at the full size.

| scale | setting | exact | KB | × limit | msgs |
|---|---|---|---|---|---|
| 1/100 (2.92M common, 3,403 vs 5,701; limit 12.199 KB) | η1 = 1.08 | 2/2 | 20.797 | 1.705 | 4.00 |
| | η1 = 1.10 | 4/4 | **21.007** | **1.722** | **4.00** |
| | η1 = 1.12 | 4/4 | 21.330 | 1.748 | 4.00 |
| | η1 = 1.15 | 5/5 | 21.707 | 1.780 | 4.00 |
| 1/1000 (292K common, 340 vs 570; limit 1.218 KB) | η1 = 1.20 | 12/12 | 2.295 | 1.884 | 4.00 |
| | η1 = 1.30 | 24/24 | 2.429 | 1.994 | 4.00 |

Scaled by 100 the η1 = 1.10 line is 2.10 MB, 2.8 times less than CommonSense, in 4 messages. Three things
had to change for this shape:

* **The smaller set sends message 1.** The sender's unique elements are paid twice, the receiver's once,
  and the party with the smaller set has fewer of them (model: 1.75× against 2.0× the other way round).
* **New mixes.** The mixes of the tables above have thresholds 29 to 46 % above the entropy here; the
  ones designed for this shape 3 to 6 %.
* **A damped decoder.** Rows hold about 2,000 variables, and undamped flooding BP oscillates on them:
  up to half of the small runs never started although the sketch was 30 % longer than the entropy.
  Damping (0.5) removes that completely. In the earlier, denser settings it changes nothing
  (`fpdf/runs/h1.jsonl`: 1000 vs 1000 at η1 = 1.13, the same cost and message counts with and without).

Also found: weight-2 columns leave a wrong but self-consistent answer here (caught by the hash, not
repaired by top-ups), so the mix used at 1/100 has none (threshold 1 % higher).

**The real files, full size (2026-11-19).** The paper's two one-day snapshots (22392874 and 22399992),
cut by key prefix into 128 parts and sent together in the same 4 messages. Sizes were estimated: Alice
sizes each part from the totals divided by 128, with margin 0.04.

| | bytes | × limit (1.2201 MB) | messages |
|---|---|---|---|
| **FP-DF** | **2.158 MB** | **1.769** | **4** |
| CommonSense | 5.866 MB | 4.81 | 5 rounds |

All 128 of 128 parts were exact on the first try: no top-ups, no retries, no silent errors. The run took
4.1 h on this machine. Details: `fpdf/NOTES.md`, "Real data".

### Re-run of the subagents' numbers (fresh seeds 9101-9104, `archive/verify/verify5.sh`; output `archive/verify/verify5_df.jsonl` and `archive/cf/runs/verify5_cf.jsonl`)

| protocol, case | reported | re-run |
|---|---|---|
| CF, 1000 vs 1000 | 4.549 KB, 7.07 msgs, 200/200 | 4.565 KB (2.258×), 6.73 msgs, 48/48 |
| CF, 200 vs 2000 | 4.524 KB, 7.06 msgs, 48/48 | 4.448 KB (2.187×), 7.00 msgs, 24/24 |
| DF, 1000 vs 1000, sizes known | 5.25 KB, 5.5 msgs, 16/16 | 5.26 KB (2.60×), 5.7 msgs, 15/16 |
| DF, 1000 vs 1000, estimator charged | 5.86 KB, 7.6 msgs, no retry | 6.29 KB (3.11×), 9.5 msgs, 16/16 after 2 retries |
| DF, 200 vs 2000, sizes known | 3.105 KB, 9.4 msgs, 16/16 | 3.10 KB (1.52×), 8.5 msgs, 15/16 |
| DF, 200 vs 2000, estimator charged | 3.86 KB, 10.9 msgs, 2 retries in 16 | 4.20 KB (2.06×), 18.6 msgs, 16/16 after 3 retries |

The byte counts with known sizes reproduce. With the estimator charged the DF numbers depend on how
many trials need a retry (2-3 of 16 here), so they are 7-9 % worse on these seeds than reported.

## Reading

* FP-DF is the best protocol of this study in every case tested, in bytes and in messages:
  2.02× in exactly 4 messages for symmetric differences (round 4: 2.50-2.52× in 7.75-8.1), 1.43× for 200 vs 2000
  (round 4: 1.57× in 7.4), 1.92× at the paper-like scale.
* It is still 2× and not 1×. With ideal codes every linear-sketch protocol found here sits at
  "3L + log2 c" per pair of unique elements against the limit 2L (1.6-1.8× at L = 8.1 bits): one party has
  to learn something about the other party's unique elements before it can say which of the common
  candidates are missing, and that information is paid twice. CF trades it for bucket-level counts
  (2L + 2·log2(e·c1) plus recursion, the same 1.7× at this L) and needs more messages.
* The remaining code overhead is the finite-size waterfall of message 1 at d = 1000 (η1 = 1.13-1.15
  against a DE threshold of 1.07-1.10). Mixes with lower thresholds from the repaired LP
  (`fpdf/NOTES.md`) change nothing at this size and help at d = 10000.
* What is left besides the code: the list of Bob's ambiguous buckets (5 %). It cannot be dropped
  cheaply; the reason is in `fpdf/NOTES.md` ("Why the list of ambiguous buckets stays").
* Not settled by the four messages: three unique elements on one fingerprint (0.24 % of the runs at
  d = 1000, 2.2 % at d = 10000). The checks catch it and the run is repeated; a second finder pass
  would be the cheaper answer and was not implemented in this round (it is now, see below).


## Added 2026-11-19

- Added 2026-11-19: the limit itself. eq. (6) cannot be reached by a two-way protocol; the exact limit
  (information complexity of AND) is eq. (6) + (2m + m ln(M/m))/ln 2 bits, 1.127x at the Ethereum shape and 1.18x for 1000 vs 1000 with 100k common, and
  it needs unboundedly many rounds. With three sketch messages the floor is 1.22x (1.27x for cell-count
  sketches), for FP-DF's structure 1.49x; FP-DF measures 1.77x on the real pair (`theory/NOTES.md`).
- Added 2026-11-19: C2F, a coarse-to-fine protocol built on that analysis, is exact in 6 of 6 runs at
  1.66x on the Ethereum 1/100 shape, in 6-8 messages (FP-DF: 1.72x in 4). A small gain for a more
  fragile protocol (`archive/c2f/NOTES.md`).

## Added 2026-11-23

- The triple coincidences are settled now. With the option `repair=1` Bob adds a check of the counts he
  believes Alice has, the values that fail it or cannot be read are compared element by element in
  messages 3 and 4, and a second finder after a failed result check settles what is left in two more
  messages (`fpdf/NOTES.md`, "Repair pass"). The pass is off by default and the numbers above are without
  it; with it the headline line at 1000 vs 1000 costs 4.096 KB (2.03x) in 4 messages.
- The paper's second Ethereum pair, fifty days apart (5,636,348 and 16,885,834 unique elements): 29.084 MB
  = 1.750x the limit in 6 messages, 128 of 128 parts exact, against CommonSense's 118.1 MB in 5 rounds
  (`fpdf/NOTES.md`, "Real data: the paper's fifty-day pair"). One fingerprint in a hundred carries a
  difference there, so every part has triples and the run needs the repair pass.
