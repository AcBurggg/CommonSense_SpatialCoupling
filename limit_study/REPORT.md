# From CommonSense to near the limit

This report picks up where the CommonSense paper and the first study in `../sc_study/` left off (a BP
decoder for the counting sketch, spatial coupling, a simulation of the paper's two-way ping-pong). It
covers the work in this folder, `limit_study/`.

The first study put spatial coupling into CommonSense and measured it: one-way it brings the cost from
1.86× down to 1.56×, two-way it does not help. It closed with a list of next steps, and three of them are
what this report does: a cheaper way to send the counters than the paper's coder (Part 1, step 1), density
evolution for BP as the design tool (steps 2 and 3), and a two-way protocol that does not depend on strict
alternation (Part 2, round 5). Coupling is measured again on the one-bit sketch and on the final one, and
what it promises at unlimited size is reached here by another construction (step 2).

In short: one-way, a single message costs 1.005 to 1.045 times the limit on the paper's own test points,
where the paper's protocol costs 2.3 to 4.6 times. Two-way, a new protocol needs four messages and costs
2.0 times the paper's bound. On the paper's two real Ethereum pairs it costs 1.77 and 1.75 times the
bound, in four and six messages, where the paper's protocol costs 4.8 and 7.1 times. That bound cannot be
reached two-way at all: the true limit is 1.13 to 1.19 times it, depending on the instance.

All numbers come from simulators. Neither method is built into the `two_party` program yet.

**Terms.** The *limit* is the least number of bits any protocol could send: log2 C(|B|, d) one-way, and
the paper's eq. (6) two-way. "1.05×" means 1.05 times the limit. n is the size of Bob's set, d the number
of elements he has to find, and n/d the *difference rate* (101 means one element in 101 is different).
1 KB is 8,000 bits, as in the paper.

## Part 1. One-way (A is a subset of B)

Bob has to find which d of his n elements Alice lacks. The table follows the paper's first test point
(|B| = 1,010,000, 10,000 differences, limit 10.1 KB, one message) through each change.

| | what changed | cost / limit |
|---|---|---|
| paper | counting sketch, greedy decoder | 2.31× |
| first study | BP decoder instead of the greedy one | 1.86× |
| first study | plus spatial coupling | 1.56× |
| step 1 | one bit per row instead of a counter | 1.24× |
| step 2 | no coupling; the number of rows varies from element to element | 1.07× |
| step 3 | more elements per row, a few elements in very many rows | 1.045× |
| step 4 | a code for every difference rate | makes every other point work (table below) |
| step 5 | one exact finishing step after BP | 1.017× where half of B is different |

### Step 1. One bit per row

A counter is expensive to send. The paper already cuts it down: Bob can predict most of each counter from
his own set, so Alice sends it modulo a small number, entropy-coded, with a BCH patch for the rare
overflow. That machinery alone costs 17 to 32 % over what it carries.

We take the modulus all the way down to 2. Alice sends, for every row, whether an even or an odd number of
her elements landed there. Bob computes the same bit for his own set and XORs the two. What is left says
whether an even or odd number of the *missing* elements sits in each row.

One bit needs no entropy coder and no patch, so that overhead is gone. The task that is left, finding a
sparse set of columns from the parities of its rows, is the decoding problem of LDPC codes, and it comes
with a decoder (BP), an exact way to predict where the decoder works (density evolution) and a way to
design the matrix. Steps 2 to 5 apply those tools.

With the first study's coupling kept, this costs 1.24× (`oneway/archive/binary/`).

### Step 2. Vary the number of rows per element, drop the coupling

Spatial coupling decodes in a wave that travels across the sketch. At infinite size the wave always
arrives. At a million elements it gets stuck on local bad luck, and that is what holds the coupled sketch
at 1.24×.

So we drop the coupling and let the number of rows differ from element to element instead: most elements
take 2 or 3 rows and a few take 20 or 30. The number is drawn from a fixed *mix* by hashing the element,
so both sides agree on it.

The elements with many rows are settled first, because many rows vouch for them. Once settled, they clean
up the rows they share with the light elements, which then follow. The light elements keep the total
number of rows low. This reaches the same limit as coupling does, without a wave that can stall. The mix
is not guessed: density evolution says whether a mix decodes, and a linear program finds the cheapest one
that does (`oneway/irr/de_lp.py`).

The result is 1.07×, exact in 24 of 24 runs (`oneway/irr/osim.cpp`). None of the later steps uses spatial
coupling.

Coupling was also tried on top of the final sketch, and it does not help there. With the first study's
window of 5 %, the middle of a coupled sketch is loaded as if it had 5 % fewer rows, and the final sketch
has only 4.5 % left above the limit. On the same seeds at 1.045× the final sketch decoded 8 of 8 runs and
its coupled version 0 of 8; given 5 % more rows, the coupled version decoded 1 of 8
(`oneway/irr/NOTES_TABLE.md`, section 11).

### Step 3. Fuller rows, heavier elements

The design of step 2 was limited by what the design tool was allowed to use. Letting a row hold more
elements, and letting a few elements take up to 150 rows, brings the designed cost (the cost at unlimited
size) from 1.03-1.08× down to about 1.01× at every rate we tried. At the paper's point this measures
1.045×, exact in 35 of 36 runs. The gap between 1.045× and 1.01× comes from the finite size of the
instance, not from the design.

### Step 4. A code for every difference rate

A mix is tuned to one difference rate. The one for n/d = 101 costs 8 % more at n/d = 51 and stops working
at n/d = 141.

So there is a table of 48 mixes, from "half of B is different" to one difference in 9,635
(`oneway/irr/mix_table.txt`), and a rule that picks the mix from the two set sizes
(`oneway/irr/pick_mix.py`). Alice sends |A| anyway, so both sides pick the same mix and nothing has to be
agreed on. Two cases need their own treatment. When more than half of B is different, Bob looks for the
common elements instead of the missing ones, so the cost stops growing. When exactly half is different,
Bob's knowledge of d tells him nothing about any single element, and the right mix has a different shape
(the soliton shape of fountain codes).

With the table, all eight points of the paper's one-way experiment work in one message:

| differences | limit | CommonSense in the paper | this work |
|---|---|---|---|
| 10,000 | 10.1 KB | 2.3× | 1.045× |
| 100,000 | 60.4 KB | 2.5× | 1.02× |
| 200,000 | 97.5 KB | 2.6× | 1.02× |
| 500,000 | 172 KB | 3.0× | 1.02× |
| 1,000,000 | 250 KB | 3.3× | 1.005× |
| 1,500,000 | 303 KB | 3.7× | 1.02× |
| 2,000,000 | 344 KB | 4.2× | 1.02× |
| 2,500,000 | 378 KB | 4.6× | 1.02× |

The paper's values after the first row are read off its Figure 2a. Each of our points is 12 to 38 runs;
the counts are in `oneway/irr/runs/INDEX.md`. From 100,000 differences up, every run at the ratio shown
was exact, except at 100,000 differences itself: there 2 of 22 runs failed at 1.02× and were detected.
Both failed in the same way, which the finishing step now covers (step 5, closed chains): with that, the
two runs are exact and so are 16 of 16 on a fresh seed. The first runs of each point were made with the
earlier repair steps that step 5 replaces; the 36 runs of the 10,000 point were repeated with the one
step and gave the same 35 of 36.

These points use generated keys. The method was also run on real ones, cut from the paper's Ethereum
snapshots: for a slice of the key range, Bob holds one snapshot's entries and Alice the entries that both
snapshots share. On eight slices, with 2.2 to 2.3 million entries and 44,000 or 132,000 of them to find,
all 16 runs were exact in one message at 1.03×. At 1.02×, 13 of 16 were.

### Step 5. One exact finishing step

BP sometimes ends with every row satisfied, or nearly, and a handful of elements wrong. The 64-bit check
catches it, but the run is lost. In every such run we looked at, the wrong elements form a short chain of
elements with only 2 or 3 rows each, which can all be flipped together without disturbing any row. BP is
sure of them and wrong.

The finishing step declares a set of elements *unknown* after BP and keeps BP's answer for all the
others. The rows are then plain linear equations in the unknown elements, and they are solved exactly, the
way Raptor codes are decoded. Where the equations leave a few elements free, the set size and the 64-bit
check choose. The set of unknown elements starts as "all of them" and shrinks to "the ones BP was least
sure of" until one attempt succeeds.

This one step replaces four separate repair steps that used to follow BP: on 561 identical BP results it
is exact in 507 and the four together in 504. Where half of B is different, BP is not needed at all. The
exact solver alone reaches 1.005× in seconds, where BP needed 1.03× and six minutes. At 10,000
differences with half of B different, the cost goes from 1.05× to 1.017×.

The finishing step also uses the 64-bit check to find answers, not only to confirm them. The check is a
XOR of one hash per element, so Alice's check XORed with the check of Bob's current answer is the XOR of
the hashes of exactly the elements he still has wrong. Two things are built on that. When the exact solve leaves too many elements free to try every
combination, the answers that flip up to three of the free groups are found by table lookup. The simulator
used to decide that case from the true answer; it now carries it out, with the same results on 524 runs.
The other is a kind of error the step used to miss: two or three elements with two rows each whose rows
cancel, a closed chain. Flipping all of them changes no row, and BP is sure of the wrong side, so no set
of unknown elements contains them. A sketch has only a handful of such chains. They are listed once, and
"one candidate plus one chain" is again a single lookup. This is what the two failed runs at 100,000
differences were.

### When a run still fails: a second message

At sparse rates a run still fails about once in 12 to 36 runs. The check catches it, and Bob asks for a
second message, which is 1 % as long as the first. What he asks for depends on how the run failed, and he
can tell from the number of unsatisfied rows.

If BP did not get going, the sketch was a little short for this instance, and Alice sends 1 % more rows
of it. If BP converged and a few elements are wrong, more rows of the same sketch rarely touch them,
because the wrong elements have only two or three rows each. Alice then sends a *check block*, in which
every element takes exactly one row. A row of the block that disagrees with Bob's answer holds a wrong
element. That tells Bob where to look, and the finishing step solves those places exactly.

Nine failed runs from the batches behind this report were repeated with this fallback, among them the
one failed run of the first point and the three on real keys. All nine are exact, none with more than one
request. On the real keys at 1.02× that makes 16 of 16 exact for 1.022× on average
(`oneway/irr/NOTES_2026-11-23.md`).

### What a one-way run is now

Alice picks the mix from |A| and |B|, hashes each of her elements to its rows, and sends one bit per row,
|A|, and a 64-bit check of her set. Bob does the same with his set, XORs, runs BP with "each element is
missing with probability d/n" as his starting belief, runs the finishing step, and compares the check.
If it disagrees, he asks for a second message.

What is kept from CommonSense: a sparse matrix defined by hashes, a linear sketch that Bob subtracts his
own from, recovery of a sparse vector, one message. What is replaced:

| in the paper and the first study | now | file |
|---|---|---|
| a counter per row, entropy-coded, with a BCH patch | one bit per row, sent as it is | `oneway/irr/osim.cpp` |
| 8 rows for every element | rows per element from a table, by difference rate | `mix_table.txt`, `pick_mix.py` |
| greedy decoder; then peeling and BP on counters (`../lib/sc_decoder.hpp`) | BP on parities, then one exact finishing step | `oneway/irr/osim.cpp` |
| spatial coupling (`../lib/doro.hpp`) | not used | |

### One-way: what is not done

The second message has been run on the nine failed runs above and in batches at small sizes, where about
400 runs asked for one. It has not been run in batches at the paper's large points.

Below a few thousand differences the cost rises for lack of size. A shorter sketch has more instances on
which BP does not get going, and the distance to the limit grows roughly like one over the square root of
the number of differences. With the second message every run ends exact, for 1.07× on average at 3,000
differences, 1.11× at 1,000 and 1.19× at 300. No choice of mix changed this.

Decoding the paper's first point, a million elements, takes 10 seconds on one thread and 4 seconds on six.
It took 27 seconds before BP's messages were rearranged in memory, and larger instances gain less from
that change (1.4 to 1.5 times on one thread). The decoder is still a simulator's: the min-sum rule and
row-by-row updates, which fast LDPC decoders use, are not in it.

The large points rest on 12 to 38 runs each. The closed-chain lookup, the second message and the faster
BP came after the runs of the tables. They are off by default in the simulator (`ef_cw=1`, `topup=` and
`topup_chk=`, `bpl=1`), and the tables were not run again with them. The closed-chain lookup has been run
on 18 runs at 100,000 differences.

## Part 2. Two-way (both sides have elements the other lacks)

The table is for 1,000 unique elements on each side and 100,000 in common (the paper's bound is 2.02 KB).

| | what changed | cost / bound | messages |
|---|---|---|---|
| first study | CommonSense's ping-pong, simulated | 5.5× | 9 |
| rounds 1-2 | cheaper bytes, a decoder that models the other side, backtracking | 2.76× | 9.5 |
| rounds 3-4 | cheaper first message, tuning | 2.51× | 8.9 |
| round 5 | FP-DF, a new protocol on the one-bit sketch | 2.02× | 4 |
| | the true limit, any protocol | 1.18× | unlimited |

Every row counts all messages, from Alice's first sketch to the closing acknowledgement. The paper and
the simulators of the first three rows report *rounds*, one for each time a side decodes, so Alice's
first sketch is round one. Counted that way an exchange is two messages short: the notice that decoding
is over and its acknowledgement. Their 7, 7.5 and 6.9 rounds are therefore 9, 9.5 and 8.9 messages. In
every row both sides know in advance how many unique elements each holds.

### Why two-way is harder

One-way, Bob can list every candidate: the missing elements are among his own. Two-way, Alice's sketch
also contains elements Bob has never seen. He cannot list them, so to him they are noise spread over the
rows, and in the ping-pong both sides chip away at each other's noise round after round.

### Rounds 1 to 4. Making the ping-pong cheaper

These rounds keep the paper's counting sketch and its back-and-forth. Most of the gain from 5.5× to 2.76×
came from less overhead, not from better decoding: the per-round fingerprints and blocking were replaced
by one cheap joint check, and the counters were coded against what the receiver already knows. Two decoder
changes helped on top: one that reasons about what the other side must have decoded, which saves rounds,
and one that backtracks after BP, which lets the sketch be smaller. Rounds 3 and 4 tuned the first message
and the operating point, which gave 2.51×.

Round 4 also measured what these numbers leave out: the set sizes are assumed known, and failed runs are
left out of the averages. With the sizes estimated and every run counted, the same protocol costs 2.77×
in about ten messages. FP-DF with estimated sizes costs 2.07× in 4.3 messages.

The ping-pong has a floor. Each unique element of the sender lands in several rows, and the receiver has
to account for every one of those rows without knowing the element. That is paid once per row, and then
the element is described again when it is reported back. No tuning removes it, which is why round 5 uses
a different protocol.

### Round 5. FP-DF: make the other side's elements listable

Hash every element to a short *fingerprint*, a number in a range eight times the set size. Bob cannot list
Alice's unknown elements, but he can list all fingerprints. So message 1 is a one-bit sketch not of
Alice's elements but of how many of her elements carry each fingerprint. Bob knows the same counts for his
own set, and the two differ only at the fingerprints of unique elements, his and hers. That is the one-way
problem of Part 1, and he solves it with the same decoder, in one run.

After message 1 Bob knows which of his elements Alice lacks, and at which fingerprints she holds something
he lacks. Message 2 tells her so directly, as a subset of the fingerprints she occupies, which costs
exactly its entropy and needs no sketch. Messages 3 and 4 settle the few fingerprints where two elements
collide and acknowledge. That is four messages, whatever the sizes.

One case is beyond the four messages: three unique elements on the same fingerprint. The counts travel
modulo 4, so three of Bob's look like one of Alice's, and the short hashes of message 3 can pair up the
wrong elements. Such a run used to be detected and repeated. A repair pass now settles it. Bob adds a
small check of the counts he believes Alice has, so she sees where his picture of her set is wrong, and
those fingerprints are compared element by element in messages 3 and 4. If the two results still differ
after that, the search that finds colliding pairs is run once more, over the final answers, and that
takes two more messages. When the pass has nothing to do it adds 0.5 % to the bytes.

FP-DF costs 2.02× in 4 messages and was exact in 144 of 144 runs. On the paper's two real Ethereum pairs
(the newest snapshot has 292 million entries):

| pair | unique elements | paper's bound | CommonSense (paper) | FP-DF |
|---|---|---|---|---|
| one day apart | 340,292 and 570,128 | 1.22 MB | 5.866 MB, 5 rounds | 2.158 MB = 1.77×, 4 messages |
| fifty days apart | 5,636,348 and 16,885,834 | 16.62 MB | 118.1 MB, 5 rounds | 29.08 MB = 1.75×, 6 messages |

The rounds are the paper's own count. Each pair was cut into 128 slices of the key range, and every slice
of both runs came out exact. In the fifty-day pair one fingerprint in a hundred carries a difference, so
three unique elements meet on one fingerprint a few times in every slice. That run needs the repair pass,
hence the six messages. The code is `twoway/fpdf/fpdf.cpp`.

What FP-DF keeps from CommonSense is the first half of its protocol: the first message is a hashed linear
sketch, and Bob decodes from it and from his own set where the two differ, with the decoder of Part 1.
What it replaces is the second half, the residual that travels back and forth: Bob says directly what he
found, and a short exchange settles the collisions. Rounds 1 to 4 kept both halves.

### The two-way limit is above eq. (6)

The paper's eq. (6) counts only what each side has to end up knowing: which of its own elements the other
lacks. But no conversation can deliver exactly that and nothing else. On the way, each side unavoidably
learns a little about elements that only the other holds, and those bits are sent too. How much is known
exactly: intersecting two sets is one AND per possible element, and the information cost of AND was worked
out by Braverman, Garg, Pankratov and Weinstein (2013). It adds about 1.4 bits per unique element to
eq. (6). For the instance of the table that puts the true limit at 1.18× eq. (6). For the one-day
Ethereum pair, where eq. (6) is larger per element, it is 1.13×; for the fifty-day pair, where it is
smaller, 1.19×. Reaching the limit needs unboundedly many rounds; with four messages the floor is about
1.24× for the instance of the table.

This explains most of FP-DF's 2.02×. Its structure, in which Bob first learns the fingerprints of Alice's
unique elements and then hands that knowledge back, costs about 1.7× even with perfect codes. On top of
that, the code of message 1 is 15 % longer than ideal at this size, and the list of colliding
fingerprints is 5 % of the total. Getting well below 1.7× needs a different structure, not a better code
(`twoway/theory/NOTES.md`).

### Tried and not adopted

CF sends coarse counts first and then one clean one-way sketch per side: 2.25× in about seven messages.
C2F refines FP-DF so that Bob learns less about Alice's elements. On an instance with the proportions of
the Ethereum pair at 1/100 of its size it costs 1.66× against FP-DF's 1.72×, but it needs six to eight
messages, and two of its steps are costed, not run. Spatial coupling does not help two-way
(`../sc_study/REPORT.md`, section 6), and none of the rounds changed that.

### Two-way: what is not done

The hash checks are done by comparing with the true answer (their bits are charged), and the entropy coder
of message 2 is charged at its ideal length. The repair pass came after the runs of the table, which were
made without it. It has been run on the fifty-day pair, on a small test dense enough to have such a
collision in nearly every run (1 of 32 runs exact without it, 32 of 32 with it), and on six runs at
10,000 against 10,000, all exact, two of them in six messages. That case rests on a dozen runs in all.
The fifty-day run took 7.4 hours on a desktop with 12 threads; the simulator is not built for speed.

## Related work

The one-bit sketch of Part 1 is syndrome decoding with side information: the sender transmits the syndrome
of a sparse parity-check matrix, and the receiver decodes it by BP against what it already holds. The
technique is standard in LDPC-based compression (Caire, Shamai, Verdú, 2003) and in key reconciliation for
quantum key distribution. Representing a set by a syndrome over GF(2) goes back to PinSketch and its
implementation minisketch, which use BCH codes. Varying the number of rows per element, with the
proportions chosen by density evolution and a linear program, is the design method of irregular LDPC codes
(Luby et al., 2001; Richardson, Shokrollahi, Urbanke, 2001), and Lázaro and Matuz (arXiv 2107.02573) apply
it to IBLTs. The soliton-shaped mix and the exact finishing step come from LT codes (Luby, 2002) and
Raptor codes (Shokrollahi, 2006).

The counting sketch of CommonSense corresponds to quantitative group testing, in which each test returns
the number of defective items in a pool. Mashauri, Graell i Amat and Lentmaier (arXiv 2404.11463) use LDPC
codes and spatial coupling for that problem, which is the counterpart of the first study.

Two works are closest to this one. PBS, the parity bitmap sketch (Gong et al., PVLDB 2020,
arXiv 2007.14569), hashes elements into bins and keeps one parity bit per bin, as the one-bit sketch and
the first message of FP-DF do. PBS addresses set reconciliation, where the receiver has to recover
elements it has never seen, so it corrects the bitmap with a BCH code and adds XOR sums of the elements.
Liu, Xu, Yang and Zhou (arXiv 2611.11409, 2026) formulate set reconciliation as the recovery of a sparse
vector from its GF(2) syndrome and construct a sketch within O(d) bits of the counting bound. Their
problem has the same form as the one-way setting here. Their construction is algebraic, assumes a fixed
universe and is analysed asymptotically, whereas ours uses sparse matrices with BP and is evaluated by
simulation.

For a receiver that holds a superset of the sender's set, Graphene (Ozisik et al., SIGCOMM 2019) combines a
Bloom filter with an IBLT, and Liu, Zhang and Ling (arXiv 2101.09963) use polar codes.

The CommonSense paper notes that the bound of eq. (6) may not be achievable. For the two-way case,
Braverman, Garg, Pankratov and Weinstein (STOC 2013) settle this: they determine the communication cost of
set intersection exactly. The limit of 1.13 to 1.19× in Part 2 is their formula evaluated for our
instances. Their result is asymptotic. It gives the cost per element over many independent elements as
the error probability tends to zero.

To our knowledge, a hashed one-bit sketch with designed row counts and BP decoding has not been used for
set intersection, and no measured cost this close to the one-way limit has been reported. This assessment
is based on the abstracts of the works cited above and not on a complete survey.

## Part 3. Finding and running things

| what | where |
|---|---|
| one-way method | `oneway/irr/`: `osim.cpp`, `mix_table.txt`, `pick_mix.py`, `de_lp.py` |
| two-way method | `twoway/fpdf/`: `fpdf.cpp`, `de_mix.py`; the limit: `twoway/theory/` |
| the file behind a number of this report | `oneway/irr/runs/INDEX.md`, `twoway/fpdf/runs/INDEX.md` |
| what each file is | `README.md`, `oneway/README.md`, `twoway/README.md` |
| the runs on the real Ethereum pairs | `twoway/fpdf/runs/eth_real.jsonl` (one day apart), `eth_50d.jsonl` (fifty days apart); how to print their totals: `twoway/README.md` |
| the replaced attempts | `oneway/archive/`, `twoway/archive/`, each with a `README.md` |
| detail on one topic | the `NOTES*.md` of its folder |

Each folder holds its code and notes; its `runs/` holds one script per experiment and the result files.
Scripts find the folder from their own location, so the checkout can sit anywhere (in a path without
spaces). The simulators build with g++ under Linux; the design tools need Python with numpy.

    # one-way: |B| = 1,010,000, 10,000 to find, 4 runs, seed 1, at 1.045x, mix from the table;
    # the last three options switch on the second message and the faster BP
    bash oneway/irr/runs/tq.sh my_test.jsonl 1010000 10000 4 1 "1.045" interp one=1 ef_cw=1 topup=0.01 topup_chk=0.01 bpl=1

    # two-way: 1,000 against 1,000, 100,000 common
    bash twoway/fpdf/runs/run.sh my_test.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=4 seed=1 topup_max=6

    # after editing a simulator or a design tool: confirm that no result changed
    bash oneway/irr/runs/regress.sh
    bash twoway/fpdf/runs/regress.sh
    bash oneway/irr/runs/regress_design.sh      # needs numpy

Results are appended to the named file in `runs/`, one line per batch. Each regression script re-runs a
fixed set of small cases and compares every number with a stored reference; it prints `REGRESS_OK` when
nothing changed.

Each of `osim.cpp`, `fpdf.cpp`, `de_lp.py`, `de_mix.py` and `pick_mix.py` starts with a map of the file
and of the method, and marks which parts are the method and which are older steps kept so that recorded
experiments still run.
