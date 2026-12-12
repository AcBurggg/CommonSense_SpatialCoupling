# Two-way (bidirectional) SetX: synthesis of the four-approach study

*Layout (2026-11-23): each approach has its own folder under `twoway/archive/` (fpdf and theory are in `twoway/`), with code and notes in the folder, scripts and result files in its `runs/`, and independent re-runs in its `verify/` where present. A folder's own commands are run from inside its `runs/`, with its tools called as `python ../<tool>.py`; the Reproduce block below is run from the study folder. Development runs and logs were removed after a review, so a file marked not kept is not in the folder; "Files behind the numbers" at the end says which file holds each table.*

Setting: `n = |A ∩ B| = 100000`, `k = 5`, uniform matrix unless stated otherwise.
- Symmetric case: `|A\B| = |B\A| = 1000`, LB = 2.02 KB.
- Asymmetric case: `|A\B| = 200`, `|B\A| = 2000`, LB = 2.03 KB.

Every approach lives in its own copy of `sc_study/bidir_sim.cpp` under `limit_study/twoway/archive/<name>/`. With
default arguments each copy reproduces the original simulator bit for bit, and each verifier
checked this against a fresh build of the untouched `sc_study/bidir_sim.cpp`. Each approach was then
re-run by an independent, adversarial verifier on fresh seeds. Every number in the main table
below comes from those verifier runs.

## Bottom line

All four approaches beat the two-way baseline after verification, and none of them leaks
information. Baseline on fresh seeds:
- symmetric: BP 10.7-11.2 KB, MP 11.2-11.4 KB, both in 7 rounds, i.e. 5.3-5.6x LB;
- asymmetric: 7.6-7.8 KB, about 3.8x LB.

Best verified results:
- **costlayer**, symmetric: **7.13 KB = 3.52x LB** in about 6.5 rounds (-35%).
- **costlayer**, asymmetric: **3.91 KB = 1.92x LB** (-49%).
- **jointdec** has the fewest rounds: 7.41 KB in about 5 rounds symmetric, and 4.26 KB in about
  3 rounds asymmetric.

So the symmetric case is still about 5.1 KB, or 3.5x, above the lower bound. Most of the saving
is not better decoding. It comes from removing protocol overhead: per-round SMF fingerprints and
blocking are replaced by a cheap check that reverts hallucinations jointly, and the coding is
better. Only the backtracking decoder (`backtrack`) lowered the sketch size at which decoding
succeeds: symmetric 7.0x to 5.5x, asymmetric 5.0x to 3.5x. Nobody has combined the approaches
yet. Spatial coupling is not rescued by any of them.

## Verified results (fresh seeds, 8 trials per seed, threads=3; KB averaged over successful trials)

(No result file is kept for most of this table: the verifier outputs were in WSL `/tmp/cs/verify_<name>/`,
which has been wiped. Only these entries match rows of `combined/runs/results.jsonl` (same binary,
same seed and settings), which `combined/runs/final.sh` recomputes: costlayer sym 7.12 / 7.14
(seeds 7 / 13) and asym 3.91 (seed 7), the BP 7.0 baseline 11.08 on seed 7, and the asymmetric BP baseline
values 7.58 and 7.74 (seeds 7 and 13). See "Files behind the numbers".)

| scheme | case | config | verified KB (seeds) | x LB | rounds | success | verdict |
|---|---|---|---|---|---|---|---|
| baseline BP | sym | ratio 7.0 | 10.71 / 11.24 / 11.14 / 11.08 (20261116 / 9001 / 99 / 7) | 5.3-5.6 | 7.0 | 8/8 | reference |
| baseline BP | sym | ratio 7.5-8.0 | 10.83-10.95 (7, 13) | 5.4 | 7.0 | 8/8 | reference (best baseline) |
| baseline MP (paper) | sym | ratio 8.5 | 11.19 / 11.36 / 11.27 | 5.5-5.6 | 7.0 | 8/8 | reference |
| **costlayer** | sym | ratio 7.5, full stack | **7.12 / 7.14** (7, 13) | **3.52** | 6.25 / 6.75 (+ up to ~1 uncounted) | 8/8 | confirmed |
| **jointdec** | sym | ratio 7.0, jd, smf=0, verify=2, cf=0.5 | 7.34 / 7.37 (20261116, 9001); 7.41 with a stricter hash | 3.63-3.67 | 5.12 / 4.88 | 8/8 | confirmed |
| jointdec | sym | ratio 7.5 | 7.43 / 7.43 | 3.68 | 4.25 / 4.62 | 8/8 | confirmed |
| **protocol** | sym | ratio 8, hybrid, fp_mode=3 | 7.80 / 7.84 / 7.62 (7, 13, 99 with 16 trials); 7.72 trial-weighted | 3.82 | 6.88 / 6.88 / 6.50 | all ok | confirmed |
| **backtrack** | sym | ratio 5.5, bt, fp=diff, float, avoid | 7.77 / 7.96 (20261116, 99) | 3.84-3.94 | 6.88 / 7.5 | 8/8 | partially confirmed |
| backtrack | sym | ratio 6.0 | 7.92 (20261116) | 3.92 | 6.12 | 8/8 | confirmed |
| baseline BP | asym | ratio 5.0, max_rounds=40 | 7.78 / 7.62 / 7.58 / 7.74 | 3.7-3.8 | 7.0-7.1 | 8/8 | reference |
| baseline MP | asym | ratio 8.0 | 7.73 / 7.69 / 7.68 | 3.8 | 7.0 | 8/8 | reference |
| **costlayer** | asym | ratio 5.0, full stack | **3.91** (7) | **1.92** | 6.0 | 8/8 | confirmed |
| **jointdec** | asym | ratio 5.0 | 4.25 / 4.27 (20261116, 9001) | 2.10 | 3.0 / 3.12 | 8/8 | confirmed |
| **protocol** | asym | ratio 5.0 | 4.29 / 4.32 (7, 13) | 2.12 | 5.5 / 5.75 | 8/8 | confirmed |
| **backtrack** | asym | ratio 3.5 | 4.65 (20261116) | 2.29 | 5.0 | 8/8 | confirmed |

Claims that were not verified, or were refuted:
- **REFUTED as an operating point:** backtrack asym ratio 3.0 at 4.39 KB, claimed 8/8. On a fresh
  seed it went 5/8, with detected failures. Its 4.34 KB average leaves out the failed runs.
- **UNVERIFIED:** backtrack sym ratio 5.0 at 8.18 KB, which was not re-run. At small scale,
  ratio 4.5 succeeded only 36/60.
- **Slightly optimistic (tuned on seed 1):** the explorers' own seed-1 headlines, namely
  protocol 7.55, costlayer 7.11, jointdec 7.39-7.40 and backtrack 7.87. The fresh-seed values in
  the table replace them.
- **Small-scale stress (n=20000, dA=dB=200, 48-60 trials):** 0 silent errors for every approach
  tested. backtrack at 5.5 had 1/60 detected failures, against 0/60 for BP 7.0.

## Per approach

### costlayer: same ping-pong and decoders, cheaper bytes (`twoway/archive/costlayer/`)

**What was tried**, all fully charged:
- `fp=end`: SMF avoidance is replaced by one 2-stage disjointness check when the residual
  reaches zero. The party with the smaller decoded set sends a bitmap of short hashes, the other
  party returns hits with 32-bit second hashes, and the first party acks each hit with 1 bit.
- `ctx=1`: a context-adaptive residual coder. Each row is conditioned on the previous one or two
  residuals, which both parties hold.
- `first=sw`: a multilevel Slepian-Wolf first message. Alice sends plane 0 raw and planes 1 and 2
  as LDPC syndromes, and Bob decodes them with real sum-product BP. The protocol then runs mod 8,
  with a 128-bit set hash.
- `commit_llr=1` instead of 3.

**What worked, and why:**
- **The end check is the largest single win:** BP goes from 11.19 to 8.92 KB.
  - SMF fingerprints every decoded element in every round (about 8.7 bits per element per
    party), and its blocking holds back true elements, which forces extra rounds.
  - A common hallucination is an element of A ∩ B that both parties commit. It is
    residual-neutral, because Bob's +1 and Alice's -1 cancel. Reverting it on both sides at the
    end therefore costs no decoding round.
- **The context coder saves 0.5 KB.** r2 is highly predictable from r1: Alice clears the rows
  where r1 < 0.
- **The SW first message saves 1.1 KB:** 1.88 bits/counter, against 2.46 for the CS
  mod-q + BCH coder and an entropy of 1.72.
- **The lower commit threshold** pays off only because wrong commits are now cheap to undo.

**What failed:**
- Letting BP resolve mod-q aliasing (q = 3, 4, 5). Round-1 BP is near its threshold, and losing
  the sign of |y| = 2 rows kills the decode wave.
- Count-based noise rates, k = 4 or 6, and lower ratios.
- Compressing r1: it is unchanged at about 17 kbit, because it has no shared context.

**Verifier concerns:**
- About 1-2 bits and up to about 1 round are not counted: the verdict ack and the placement of
  h(D_A).
- The hash false-accepts (2^-32 to 2^-64) are emulated with ground truth rather than simulated.
- The SW rate margins were tuned on seed 1. Fresh seeds needed slightly more increments, which
  cost about 0.005 KB.

### jointdec: model the other party explicitly (`twoway/archive/jointdec/`)

**What was tried:**
- **The free reconstruction.** Bob holds y, his own commits and the shared residual. From these
  he computes the exact per-row counts of Alice's commits, `S_A = r - y + M x_B_hat = M x_A_hat`,
  at no cost.
- **The containment check.** Any hallucination pair has all k of its rows covered by S_A. So an
  incremental test does the job: Bob sends a ~45-bit hash per newly covered committed element,
  and Alice replies with 1 bit. This replaces fingerprints, blocking and resolve pairs.
- **The jd decoder:** exact noise mass, an active-set schedule, a lower commit threshold on each
  party's first decode (`commit_first=0.5`), and optional decimation with backtracking.

**What worked, and why:**
- **Most of the win is the protocol change.** Plain BP with smf=0 and verify=2 already reaches
  7.97 KB. Because S_A is exact, the test never misses a pair and flags only about 40-45 suspects
  per run, so verification costs 0.25 KB. Removing SMF blocking also removes the 2 forced extra
  rounds.
- A lower first-decode commit threshold saves a further 7%.
- The check also helps the paper's MP decoder: 11.35 to 8.72 KB.

**What failed:**
- The exact noise model is no better than the moment fit.
- The jd decoder with SMF kept is a wash (11.04 KB), because SMF blocking, not the decoder,
  sets the round count.
- Decimation with backtracking is worse: 7.51 vs 7.40 KB. Below threshold it overfits the noise.
- Committing at LLR > 0 every round makes false commits cascade.
- The decoding threshold did not move: symmetric 5.5 and asymmetric 4.5 still fail.

**Verifier concerns:**
- The hash is sized at 1e-7 per batch rather than SMF's stricter 1e-7/dB. Adding ~10 bits per
  suspect gives about +0.05 KB, which is why the table shows 7.41.
- `alice_answer` touches Bob's object in the code, but it is information-equivalent to the
  protocol.
- With no check at all, 46/48 runs end with a zero residual but the wrong sets. That shows the
  check is necessary and that silent-error detection works.

### protocol: re-sized later messages, BP kept (`twoway/archive/protocol/`)

**What was tried:**
- The first message is unchanged.
- Each later message is sized to the work still expected. It is either a **fold** of the
  sender's residual onto fewer rows (rANS coded, since the sender knows it exactly) or a
  **fresh** re-randomised Slepian-Wolf sketch. A hybrid rule picks fresh after heavy-noise or
  stalled steps.
- BP carries soft information (extrinsic LLRs) from all earlier messages and can un-commit
  earlier false positives.
- The SMF is replaced by a 3-step disjointness check at the end.

**What worked, and why:**
- **Later messages:** 3.44 to 1.80 KB. The baseline re-sends a full l-row residual every round,
  even when only a few elements remain.
- **Fingerprints plus resolve:** 2.55 to 0.86 KB, from the end check.
- **The hybrid rule** removes the stall cliff of all-fold. A fold inherits the previous
  geometry's cancellations, so it stalls; a fresh sketch breaks that.

**What failed:**
- Coupled first messages (11.68 KB, 3/4 success) and coupled one-way or noisy steps.
- All-fold below fold_ratio about 8.
- Very aggressive commits (tau = -1).
- There is a hard cliff below first-message ratio 7.5 (symmetric) and 5 (asymmetric).

**Verifier concerns:**
- About 8 bits and 1 round are uncounted in a rare branch of the end check.
- The fresh-sketch coder is tuned at max(estimated, true) load, the same oracle tuning the
  baseline uses for message 1. In the final config later messages are mostly folds, whose cost
  is exact.
- Parameters were tuned on seed 1, so the seed-1 result was about 2% optimistic.

### backtrack: a verifying, backtracking per-party decoder (`twoway/archive/backtrack/`)

**What was tried:**
- `decoder=bt`: BP followed by a local search with flips and swaps on the exact Poisson-noise
  posterior of the party's view. The search keeps an element committed only if reversing it,
  even with the best compensating swap, costs more than a margin.
- `bp_float`: candidates blocked by the other party float instead of being clamped to 0, so they
  can explain the other side's ghost +1s.
- `fp=diff`: the receiver learns the sender's commits from D = received residual - sent
  residual, with a sender-side visibility guard. This removes round-2+ fingerprints and sends no
  new message.
- Per-element avoidance (`avoid_rounds=2`): the other party gets a chance to retract a
  hallucination before it is mirrored.
- Stronger global search: annealing, greedy restarts, and BP-guided decimation with undo.

**What worked, and why:**
- **It is the only approach that moved the operating ratio:** symmetric 7.0 to 5.5, asymmetric
  5.0 to 3.5. Starting from the BP fixed point, the margin-verified local search commits about
  270 true elements per round-1 decode that BP had at negative LLR.
- **The decoder alone, with the original SMF protocol, already gives 8.5-8.7 KB.** That is
  -2.5 KB.
- **Floating ghosts are essential.** Without them the search hallucinates to explain the other
  party's hallucinations, and the cost is 14.59 KB, worse than the baseline.
- **fp=diff** cuts fingerprints from 2.2 to 0.88 KB.
- **Avoidance** cuts resolve pairs from 0.74 to 0.16 KB.

**What failed:** a stronger MAP search is *worse*. Each party decodes below its per-round
information threshold, so the posterior mode is not the truth. Annealing and greedy restarts find
configurations with a higher posterior than the truth: -13441 against -13877 for the truth, and
the greedy start gives 398 true + 516 false commits. Exact zero-decisions and DFS repair never
fire, because a party's view does not depend on its own commits.

**Verifier concerns:**
- The asymmetric ratio 3.0 headline is not reliable (5/8 on a fresh seed). The 3 failures stop
  at 5 rounds, likely because the inherited FINISHED rule fires after guard deferrals.
- The safety of fp=diff rests on the visibility guard plus the 60-bit resolve check. Like SMF,
  this is probabilistic, not a proof.

## Did backtracking help? Is spatial coupling rescued?

Backtracking helped in two forms and hurt in a third.

1. **Local backtracking near the BP fixed point helps.** This is the professor's
   "modified decoder" in its useful form: margin-verified flips and swaps on the exact posterior,
   with floating ghosts (backtrack). It is the only thing that let decoding succeed with a
   smaller sketch.
2. **Cross-party backtracking helps the most bytes.** Hallucination pairs are reverted jointly
   after a cheap check: the end check in costlayer and protocol, the incremental S_A containment
   check in jointdec, and un-commit in protocol. Because undo is cheap, every decoder can commit
   aggressively (commit_llr=1, commit_first=0.5, tau=1), which shrinks Bob's first residual.
3. **Global search backtracking hurts.** This was found independently in backtrack and jointdec.
   It covers decimation with undo, annealing and restarts. Below the per-round information
   threshold, more search finds wrong configurations that score higher under the model, so
   searching harder overfits the noise.

So backtracking makes the protocol much cheaper, but it does not bring decoding close to the
Shannon limit. The LB ratio went from about 5.5x to about 3.5x mainly through overhead removal.

**Spatial coupling is not rescued**, in any approach:

| approach | coupled | uniform |
|---|---|---|
| jointdec, symmetric | 7.63-7.68 KB | 7.39-7.40 KB |
| jointdec, asymmetric | 4.44 KB | 4.25 KB |
| protocol, coupled first message | 11.68 KB, 3/4 success | 7.55 KB |
| backtrack, ratio 6.0 | 8.63 KB | 7.94 KB |

The coupled figures in this table are the explorers' runs. The verifiers did not re-run coupling.

The mechanism is the one in REPORT §6.3, now confirmed with better decoders. The other party's
undecoded elements are -1 noise with the same spatial profile as your own signal. So the coupled
boundary is not much easier to decode, and Bob's round-1 noisy BP decodes the same fraction with
either matrix (about 66% in jointdec, 85-90% in protocol). The wave does not cross the bulk
within one noisy decode, and each extra alternation costs a message.

## Where the remaining gap is

Breakdown of the best verified point: costlayer, symmetric, ratio 7.5, 7.11-7.14 KB, against an
LB of 2.02 KB.

| message | KB | share | comment |
|---|---|---|---|
| first message (SW, 3 planes) | 3.53 | 50% | Entropy of y over l counters is 3.22 KB. The first message alone is 1.75x LB. A first-type sketch carries at most about 0.26 useful bits per coded bit, and BP extracts about 0.19 (`protocol/sim proto=calc`). |
| r1 (Bob to Alice) | 2.12 | 30% | No shared context. Its Slepian-Wolf bound given Alice's set is about 8.1 kbit + H(Bob's leftover), roughly 1.0-1.3 KB. |
| r2, r3 | 0.41 | 6% | Already context-coded. |
| end disjointness check | 1.03 | 14% | About 8.2 bits per element of the smaller set. jointdec's S_A-filtered check costs about 0.25 KB, because only about 40-45 covered suspects get hashed. |
| headers, final message, set hash | 0.02 | 0% | |

**Three most promising next steps**, in order of expected gain per effort. All are untested, and
the gains may not add up.

1. **Replace costlayer's end check with jointdec's S_A containment check.** Expected gain is
   about -0.8 KB, which would bring the symmetric case to about 6.3 KB. Both detect the same
   pairs, but the containment test hashes only the roughly 40 covered suspects instead of every
   decoded element. It also gives jointdec's lower round count. One point to check: under
   costlayer's mod-8 view, Bob holds S_A only mod 8, so a row with S_A = 8 would look empty.
   This is rare but must be handled, or Bob must keep exact y.
2. **Put backtrack's bt decoder (search plus floating ghosts) under the SW first message and the
   cheap check.** bt lowers the working ratio from about 7.5 to about 5.5. If the SW first
   message scales with l, it shrinks from 3.53 to about 2.6 KB. r1 may grow, as it did in the
   backtrack runs, so measure the net effect. This is the one lever that attacks the dominant
   first-message term through decoding rather than coding.
3. **Code r1 using Alice's side information.** r1 is 30% of the bytes, and the bound is about half
   of what is sent now. Two options:
   - Re-size r1 as protocol does: fold it, or send a syndrome against Alice's view instead of
     a full l-row residual.
   - A multi-round joint decoder that keeps extrinsic LLRs across rounds, so a shorter r1
     suffices.

Caveats shared by every row, inherited from `sc_study/bidir_sim.cpp`:
- Both parties know dA and dB.
- Cost averages cover successful trials only, and detected failures carry no retry cost.
- The final zero-residual message is free in the baseline. costlayer charges it; jointdec and
  backtrack keep the free convention.
- 8 trials cannot certify the 1e-7 failure target.
- Nothing was run at paper scale (n = 1M).

## Reproduce

Run everything in WSL: `wsl.exe -d Ubuntu -- bash -c '...'`, with
`cd <limit_study>` first. Pipe the
output through `tr -d '\0'` if it looks garbled.

```bash
# build (NAME in costlayer jointdec protocol backtrack)
mkdir -p /tmp/cs/NAME && g++ -O3 -march=native -std=c++17 -o /tmp/cs/NAME/sim twoway/archive/NAME/sim.cpp -lpthread

S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3"          # symmetric; add seed=7 etc. for fresh seeds
AS="n=100000 dA=200 dB=2000 k=5 trials=8 threads=3"          # asymmetric

# baselines (from any of the four binaries; identical to sc_study/bidir_sim.cpp with default arguments)
/tmp/cs/costlayer/sim $S matrix=uniform ratio=7.0 decoder=bp
/tmp/cs/costlayer/sim $S matrix=uniform ratio=8.5 decoder=mp
/tmp/cs/costlayer/sim $AS matrix=uniform ratio=5.0 decoder=bp max_rounds=40
/tmp/cs/costlayer/sim $AS matrix=uniform ratio=8.0 decoder=mp

# costlayer (best bytes)
SW="decoder=bp fp=end ctx=1 first=sw sethash=1 commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10"
/tmp/cs/costlayer/sim $S  matrix=uniform ratio=7.5 $SW trace=1
/tmp/cs/costlayer/sim $AS matrix=uniform ratio=5.0 $SW max_rounds=40

# jointdec (fewest rounds)
/tmp/cs/jointdec/sim $S  ratio=7.0 decoder=jd smf=0 verify=2 commit_first=0.5
/tmp/cs/jointdec/sim $AS ratio=5.0 decoder=jd smf=0 verify=2 commit_first=0.5

# protocol
P="proto=fresh fp_mode=3 msg_type=hybrid fold_ratio=8 fold_ow_ratio=7 tau=1 rest_ratio=6.5"
/tmp/cs/protocol/sim $S  matrix=uniform ratio=8 $P
/tmp/cs/protocol/sim $AS matrix=uniform ratio=5 $P

# backtrack (lowest working ratio)
B="decoder=bt bt_mode=2 fp=diff bp_float=1 resolving_round=-1 avoid_rounds=2"
/tmp/cs/backtrack/sim $S  matrix=uniform ratio=5.5 $B
/tmp/cs/backtrack/sim $AS matrix=uniform ratio=3.5 $B max_rounds=40
```

Each `limit_study/twoway/archive/<name>/` folder has the details in `<name>/NOTES.md` and the
explorer's raw rows in `<name>/runs/results.jsonl`. Its run scripts are in `runs/` too:
`backtrack/runs/build.sh` and `backtrack/runs/final{1,2,3,4}.sh`, `protocol/runs/build.sh` and
`protocol/runs/final.sh`, and `costlayer/runs/run.sh` with `costlayer/runs/final{1,2,3,4,5}.sh`
(these were written for a copy in `~/costlayer` and now run from the repository); jointdec has no
run scripts. The verifier outputs were in WSL `/tmp/cs/verify_<name>/`, which WSL wiped on restart, so
they are not kept.

## Update: combined costlayer + jointdec (`twoway/archive/combined/`)

`combined/sim.cpp` starts from costlayer and replaces its end check with jointdec's incremental
S_A containment check (`fp=sa`) plus the jd decoder. Two additions make it work:

- **Overflow list (`sa_ovf=1`).** costlayer's first message leaves Bob only y mod 8, so Bob
  knows S_A only mod 8. Alice therefore lists rows where S_A >= 8. In practice the list is empty
  (about 1 bit per message). Running mod 4 / mod 3 forces it to be needed: with the list all 64
  trials succeed, without it 57/64 and 64/64 runs end in silent errors.
- **Fewer SW re-send rounds.** `sw_list=10` adds list decoding against a 42-bit plane hash, and
  `sw_nodup=1` removes weight-2 codewords. NACK pairs per run drop from ~1.3 to ~0.2.

Details are in `combined/NOTES.md`. The workflow verifier passed the code audit: no leakage, and
only the inherited ~1-bit / <=1-round conventions are uncounted. Its full-scale reruns did not
finish, so the numbers below were rerun independently on seeds 31337 and 2718, which no agent
tuned on (8 trials each, 0 silent errors everywhere):

| case | baseline BP | combined | x LB | rounds |
|---|---|---|---|---|
| symmetric (LB 2.02 KB) | 10.97 / 11.16 KB, 7 rounds | **6.18 / 6.20 KB** | **3.06-3.07** | 4.62 / 4.38 |
| asymmetric (LB 2.03 KB) | ~7.6-7.8 KB (table above) | **3.61 / 3.63 KB** | **1.78-1.79** | 4.12 / 4.25 |

The builder's own seeds (7 / 13 / 424242) gave 6.20 KB in 4.63 rounds symmetric, matching the
fresh-seed reruns. Asymmetric gave 3.61 KB in 3.46 rounds; the fresh seeds needed ~0.7 more
rounds, at the same bytes.

Command, fewest bytes. Add `max_rounds=40` for the asymmetric case, and use `ratio=5.0` there:

    sim n=100000 dA=1000 dB=1000 k=5 trials=8 matrix=uniform ratio=7.5 ctx=1 first=sw sethash=1 \
      sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa decoder=jd commit_llr=1 \
      sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03

Remaining gap at 6.2 KB:

| part | KB | share |
|---|---|---|
| first message | 3.54 | 57% |
| Bob's first residual r1 | 2.12 | 34% |
| everything else | ~0.55 | 9% |

The end check is now ~0.1-0.16 KB, so the next levers are the backtracking decoder (a smaller
working sketch, which shrinks the first message) and coding r1 with Alice's side information.

## Update: combined + backtracking decoder (`twoway/archive/combined_bt/`)

`combined_bt/sim.cpp` adds backtrack's local flip/swap search (`decoder=bt bt_mode=2`) on top of
the combined stack. Three changes make it work there:

- **A mod-8 likelihood.** Under `first=sw` no party ever sees exact counters, in any round. So
  the search scores rows with an aliased-Poisson likelihood of the mod-8 view, the same view BP
  uses.
- **`sa_float=1`.** Bob does not immediately commit candidates that S_A newly covers (likely
  mirrors of Alice's hallucinations). They float for a turn. This halves the suspects (86 to 46).
- **`bt_warm=1`.** The search starts from the current commits, which is needed in the asymmetric
  case below ratio 4.5.

The workflow verifier found no leakage and no uncounted messages, and with bt off the binary
reproduces combined field for field. Results on fresh seeds (8 trials each, 0 silent errors,
0 detected failures):

| case | setting | seeds | KB | x LB | rounds |
|---|---|---|---|---|---|
| symmetric | combined, ratio 7.5 | 31337 / 2718 / 555 / 8675309 | 6.18 / 6.20 / 6.21 / 6.22 | 3.07 | 4.4-4.9 |
| symmetric | **+ bt, ratio 5.0** | same | **5.57 / 5.55 / 5.58 / 5.52** | **2.75** | 7.0-7.75 |
| symmetric | + bt, ratio 5.5 (safer) | 31337 / 2718 / 555 / 8675309 | 5.80 / 5.69 / 5.73 / 5.84 | 2.85 | 6.75-8.0 |
| asymmetric | combined, ratio 5.0 | 31337 / 2718 / 555 | 3.61 / 3.63 / 3.60 | 1.78 | 3.5-4.25 |
| asymmetric | + bt, ratio 4.5 | same | 3.59 / 3.60 / 3.58 | 1.77 | 4.9-5.75 |

Notes:
- Seed 8675309 is my independent rerun; the other seeds are the workflow verifier's. (No result
  file is kept for the seed-8675309 values 6.22, 5.52 and 5.84; the other seeds are in
  `combined_bt/verify/results.jsonl`.)
- A larger sample at symmetric 5.0 (seed 9001, 48 trials) gave 48/48 at 5.58 KB.
- **Symmetric:** -10% bytes (6.20 to 5.57 KB) for about +3 rounds.
  - The first message shrinks 3.54 to 2.79 KB. That is less than hoped, because cost per counter
    rises with load (1.89 to 2.24 bits).
  - r1 shrinks 2.12 to 1.74 KB, because the search commits 831 true / 47 false elements in Bob's
    first decode, against 243 / 33 for plain BP.
  - Later residuals and verification grow by about 0.45 KB.
- **Asymmetric:** a tie (-0.6%) that costs about 1.4 more rounds. Below 4.5, r1 and the suspects
  grow faster than the first message shrinks.
- **Robustness:** 5.0 is the cost minimum, about 0.5 in ratio above the failure region:
  - 4.5 succeeds 22/24 at 6.03 KB;
  - 4.0 succeeds 3/8;
  - at small scale, 5.0 had 3/128 detected failures (none silent), against 0/128 at 5.5.

  Use 5.0 for fewest bytes and 5.5 for margin.
- **The professor's hypothesis, net:** backtracking (local search) is what lets the sketch shrink.
  Symmetric two-way has gone 5.5x, then 3.07x, then 2.75x the lower bound. Each step trades a few
  rounds for bytes.

Remaining gap at 5.57 KB:

| part | KB |
|---|---|
| first message | 2.79 |
| r1 | 1.74 |
| later residuals + verification | ~1.0 |

## Update: round 3, stacked (`twoway/archive/round3/`, details in `ROUND3.md`)

Three levers were explored on top of combined_bt, and each was adversarially verified on fresh
seeds 31337 / 2718 / 555:

| lever | change | sym KB | asym KB | verdict |
|---|---|---|---|---|
| **firstmsg** | k = 4 instead of 5, re-tuned SW code with Bob-side priors for plane 2 | 5.27 | 3.32 | confirmed |
| **r1clip** | Bob sends positive residues of r1 (pure Bob noise, which Alice cannot use) as 0, plus a 16-bit clipped-mass sum | 5.42 | 3.50 | confirmed |
| **later_pool** | pooled verification hashes | 5.54 | 3.59 | confirmed, small |

Negative result: Slepian-Wolf coding of r1 with Alice's side information (`r1sw=1`) never beat the
plain coder, because there was only about 0.2 KB of slack.

`round3/sim.cpp` is a 3-way merge of the three levers. With the new flags off it matches
firstmsg on all 126 shared output fields. Stacked command (symmetric):

    sim n=100000 dA=1000 dB=1000 k=4 ratio=6.0 trials=8 matrix=uniform ctx=1 first=sw sethash=1 \
      sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 \
      sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 \
      sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1

Asymmetric: the same command with `dA=200 dB=2000 ratio=5.5 sw_alpha2=0.8 max_rounds=40`.

The stacked configuration had no adversarial verifier in the workflow. I verified it
independently on seeds 8675309 and 4242, which no agent used (8 trials each, 0 silent errors,
0 detected failures):

| case | combined_bt (same seeds) | stacked | x LB | rounds |
|---|---|---|---|---|
| symmetric | 5.52 / 5.65 KB | **5.08 / 5.00 KB** | **2.47-2.52** | 7.6 / 6.5 |
| asymmetric | (3.58-3.60 on other seeds) | **3.28 / 3.30 KB** | **1.61-1.62** | 3.5 / 4.25 |

(No result file is kept for this table. Only the stacked symmetric run on seed 8675309 was repeated
later, with the round-4 binary on the same command: 5.08 KB in 7.62 rounds, tag `r4bin_r3cmd_sym` in
`round4/runs/verify_independent.jsonl`.)

The synthesis agent's own runs agree: 5.074 KB on seeds 31337 / 2718 / 555 and 5.090 KB on
7 / 13 / 424242.

Small-scale stress at the stacked symmetric point (n=20000, dA=dB=200, 2 x 64 trials): 126/128,
2 detected failures, 0 silent. combined_bt at ratio 5.0 scored 125/128.

**Symmetric two-way so far:**

| version | KB | x LB | rounds |
|---|---|---|---|
| CommonSense MP | 11.3 | 5.57 | 7 |
| combined | 6.2 | 3.07 | ~4.6 |
| combined_bt | 5.57 | 2.75 | ~7.5 |
| **round3 stacked** | **5.07** | **2.51** | ~7.4 |

Remaining gap (symmetric, 5.07 KB):

| part | KB | note |
|---|---|---|
| first message | 2.73 | its entropy is 2.57 |
| r1 | 1.53 | |
| r2 | 0.39 | |
| later | ~0.29 | |
| verification | ~0.12 | |

## Update: round 4 (`twoway/archive/round4/`, details in `ROUND4.md`)

Round 4 had three levers:
- **tune:** re-tune the ratio, the SW margins and the rounds trade-off;
- **irregular:** per-element degree mix (`kdist`), plus a bt re-tune for k=4 (`bt_warm=0 float_prior=0.5`);
- **honest:** accounting with estimated d, charged retries, every message counted, and an n=1M check.

The workflow's synthesizer reported its stacked points on seeds 7 / 13 / 424242. I verified them
independently on seeds 8675309 and 4242, which no round-4 agent used. Round 3 was run on the same
seeds as the reference. Script and raw output: `round4/runs/verify_independent.{sh,jsonl}`.

**Merge sanity:** the round4 binary, given round3's exact command, reproduces round3's
seed-8675309 result exactly (5.085 KB, 7.62 rounds).

KB below uses the flattering convention (oracle d, mean over successes):

| case | round3 (same seeds) | round4 stacked | change | rounds r3 -> r4 |
|---|---|---|---|---|
| symmetric, r6.125 BT | 5.085 / 4.997 (5.041) | 5.064 / 5.053 (5.059) | **+0.017 KB (noise)** | 7.06 -> 6.75 |
| sym "<= 6 rounds" point | - | 5.292 / 5.301 | +0.25 KB | 5.88 / **6.25** (fails the <= 6 goal on seed 4242) |
| asymmetric, 4/5 mix r4.5 | 3.280 / 3.297 (3.289) | 3.190 / 3.203 (**3.197**) | **-0.092 KB (-2.8%), 1.57x LB** | 3.88 -> 6.25 |
| asymmetric, r5.25 | 3.289 | 3.224 / 3.243 (3.234) | -0.055 KB (-1.7%) | 3.88 -> 4.56 |

All of these runs were 8/8, with 0 silent errors.

Honest accounting (estimated d, retries charged, mean over all trials):

| case | round3 point, honest | round4 point, honest | ROUND4.md claim |
|---|---|---|---|
| symmetric | 5.656 / 5.950 (5.80, 2.87x) | 5.619 / 5.663 (**5.64, 2.79x**) | 5.600 |
| asymmetric | 3.928 / 3.889 (**3.91, 1.93x**) | mix 4.022 / 3.961 (3.99, 1.97x) | mix 3.601, "-5.1%" |

On the fresh seeds the honest asymmetric mix has 1 failed first attempt in 8 on each seed, which
triggers a charged retry. It ends up 0.08 KB worse than round3's point, not 0.19 KB better. The
synthesizer's "mix wins honestly" finding does not reproduce. The symmetric honest gain of
-0.16 KB comes mostly from one retry on round3's seed 4242.

Stress (n=20000, seeds 11 and 12, 2 x 64 trials, 0 silent errors throughout):
- symmetric: round4 128/128 vs round3 127/128;
- asymmetric (dA=40, dB=400): round4 mix 128/128.

**Verdict.**
- Round 4 is a plateau. The only robust byte gain is asymmetric (about -2-3%, paid for with about
  2 extra rounds).
- The symmetric case is unchanged in bytes: 2.50x LB in the flattering view, about 2.8x honest.
  Its only gain is slightly fewer rounds and slightly better stress reliability.
- Honest accounting adds about 11-20% everywhere. The d estimate (0.2 KB, plus about 15% sizing
  margin) is now the largest single fixable overhead.
- The first message alone is still 2.76 KB, 1.37x LB. Knob tuning has run out. Further progress
  needs a structural change, such as a rateless first message (no d estimate or sizing margin) or
  letting Alice's decoder side-information feed the first message.

## Update: round 5 (`twoway/fpdf/`, `twoway/archive/cf/`, `twoway/archive/df/`; details in `ROUND5.md`)

Round 4 ended with "knob tuning has run out, further progress needs a structural change". Round 5 is
that change. The counting sketch and the ping-pong are gone; both new protocols are built on the
one-bit sketch of `../../oneway/irr` (one bit per row, irregular column weights, plain BP).

- **FP-DF** (`fpdf/`, 4 messages). Message 1 is a one-bit sketch of *fingerprint counts*. Bob decodes
  his own unique elements and the fingerprints of Alice's unique elements in one BP run, so her
  elements stop being noise. Message 2 names her unique elements at exactly their entropy, without a
  sketch. Messages 3 and 4 settle the buckets where a fingerprint is shared, and acknowledge.
- **CF** (`cf/`, about 7 messages): bucket counts first, then one clean one-way sketch per party.
- **DF** (`df/`): decode-and-forward on the round-4 counting sketch; no gain over round 4.

1 KB = 8000 bits; "msgs" counts every message including the acknowledgement; 0 silent errors.

| case | protocol | exact | KB | × LB | msgs (mean) |
|---|---|---|---|---|---|
| 1000 vs 1000 (LB 2.022) | round 4 | 16/16 | 5.06 | 2.50 | 7.75 |
| | CF | 48/48 | 4.565 | 2.26 | 6.73 |
| | **FP-DF**, c = 8, η1 = 1.15 | 48/48 | **4.076** | **2.02** | **4.00** |
| 200 vs 2000 (LB 2.034) | round 4 | 16/16 | 3.20 | 1.57 | 7.4 |
| | **FP-DF**, c = 48, η1 = 1.15 | 24/24 | **2.899** | **1.43** | **4.00** |
| 10000 vs 10000, common 1M (LB 20.24) | CF | 6/6 | 43.15 | 2.13 | 8.17 |
| | **FP-DF**, c = 8, η1 = 1.10 | 3/3 | **38.93** | **1.92** | **4.00** |
| 1000 vs 1000, sizes estimated ±10 % | round 4, estimator charged | 16 runs | 5.64 | 2.79 | ≈ 10 |
| | CF, estimator not charged | as reported | 4.531 | 2.24 | 7.44 |
| | **FP-DF**, estimator not charged | 48/48 | **4.194** | **2.07** | **4.29** |

**Verdict.**
- The symmetric case went from 2.50× in 7.75 messages to 2.02× in exactly 4 (144 of 144 runs at
  η1 ≥ 1.15 without a top-up), the asymmetric case from 1.57× to 1.43×, and the paper-like scale is at
  1.92×. Against the published ping-pong (5.5×, 7 rounds) that is a factor 2.7 in bytes.
- It is not near 1×, and within this family it will not be: with ideal codes the structure costs
  1.68× (Bob learns the fingerprints of Alice's unique elements and hands them back). What is left on
  top is the code overhead of message 1 (15 % at d = 1000, 10 % at d = 10000) and the list of Bob's
  ambiguous buckets (5 %).
- Spatial coupling plays no role in any of this: the one-bit sketch with irregular column weights and
  no coupling is the better code at these sizes, one-way and two-way.
- Simulator-level, like everything in this report. Hash checks are modelled (their bits are charged),
  the entropy coders of message 2 are charged at their ideal length, and the paper-scale line has 3
  runs (6 with the next overhead step).
- Not settled by the four messages: three unique elements on one fingerprint. The checks catch it and
  the run has to be repeated: 0.24 % of the runs at 1000 vs 1000, 2.2 % at 10000 vs 10000
  (`fpdf/coincidence_mc.py`; two such runs occurred at 10000 vs 10000 in a batch that is not in the
  table). Expected cost with repeats: +0.2 % and +2 %.
- Added 2026-11-18: at the shape of the paper's Ethereum pair (differences 500 to 850 times rarer than
  entries), run at 1/100 of its size, FP-DF is exact in 4 messages at 1.72× the limit (15 of 15 runs at
  8 to 15 % code overhead; the paper's CommonSense result there is 4.81× in 5 rounds). It needed the
  smaller set to send first, mixes for sparse differences and a damped decoder (`ROUND5.md`,
  `fpdf/NOTES.md`, "Ethereum shape").
- Added 2026-11-19: on the paper's real Ethereum files at full size (292M entries each), cut into 128
  key-prefix parts with estimated sizes: 2.158 MB = 1.769× the limit, exact in 4 messages (128 of 128
  parts, no top-ups), against CommonSense's 5.866 MB in 5 rounds (`fpdf/NOTES.md`, "Real data").
- Added 2026-11-19: the limit itself. eq. (6) cannot be reached by a two-way protocol; the exact limit
  (information complexity of AND) is eq. (6) + (2m + m ln(M/m))/ln 2 bits, 1.127x at the Ethereum shape and 1.18x for 1000 vs 1000 with 100k common, and
  it needs unboundedly many rounds. With three sketch messages the floor is 1.22x (1.27x for cell-count
  sketches), for FP-DF's structure 1.49x; FP-DF measures 1.77x on the real pair (`theory/NOTES.md`).
- Added 2026-11-19: C2F, a coarse-to-fine protocol built on that analysis, is exact in 6 of 6 runs at
  1.66x on the Ethereum 1/100 shape, in 6-8 messages (FP-DF: 1.72x in 4). A small gain for a more
  fragile protocol (`c2f/NOTES.md`).

## Files behind the numbers

Paths are relative to `twoway/archive/`. Scripts are run from inside the `runs/` (or `verify/`)
folder that holds them; each finds the study folder by itself and builds its binary into WSL
`/tmp/cs/`.

- **Verified results (fresh seeds), and the refuted / unverified claims under it.** No stored file
  for almost all of it: the verifiers wrote to WSL `/tmp/cs/verify_<name>/`, which was wiped. The
  exceptions are the entries that equal rows of `combined/runs/results.jsonl` (`combined/runs/final.sh`):
  costlayer sym 7.12 / 7.14 (seeds 7 / 13) and asym 3.91 (seed 7), BP 7.0 on seed 7 (11.08), and
  the asymmetric BP values 7.58 / 7.74 (seeds 7 / 13). The same file has jointdec on seeds 7 / 13 /
  424242 (sym 7.28 / 7.41 / 7.34), but not the seeds of the table.
- **The explorers' seed-1 numbers in "Per approach".** costlayer: `costlayer/runs/results.jsonl`
  (`costlayer/runs/final{1,2,3,4,5}.sh`, which call `costlayer/runs/run.sh`), the failed variants
  in `costlayer/runs/explore.jsonl`. jointdec: `jointdec/runs/results.jsonl` (commands in
  `jointdec/NOTES.md`; no run scripts). protocol: `protocol/runs/results.jsonl`
  (`protocol/runs/final.sh`). backtrack: `backtrack/runs/results.jsonl`
  (`backtrack/runs/final{1,2,3,4}.sh`) and, for the search variants, `backtrack/runs/explore.jsonl`
  (command lines not recorded).
- **Spatial coupling table.** jointdec: `jointdec/runs/results.jsonl` and
  `jointdec/runs/explore_asym_sc_r4.5_1trial.jsonl`; protocol: `protocol/runs/results.jsonl`
  (`protocol/runs/final.sh neg`); backtrack: 8.63 KB in `backtrack/runs/explore.jsonl`, 7.94 KB in
  `backtrack/runs/results.jsonl`.
- **Where the remaining gap is.** costlayer's per-message trace at ratio 7.5 in
  `costlayer/runs/results.jsonl` (`trace=1`). The 0.26 / 0.19 bits per coded bit come from
  `protocol/sim.cpp` with `proto=calc`, which prints them; no result file is kept for them.
- **combined update.** Fresh seeds 31337 / 2718 (combined and baseline BP):
  `combined_bt/verify/results.jsonl` (`combined_bt/verify/verify.sh`). Builder's seeds 7 / 13 /
  424242 and the remaining-gap table: `combined/runs/results.jsonl` (`combined/runs/final.sh`;
  `combined/summarize.py` prints the breakdown). Overflow-list stress: `combined/runs/stress.jsonl`
  (`combined/runs/stress.sh`). NACKs ~1.3 to ~0.2: `combined/runs/sw_eval.jsonl`
  (`combined/runs/sw_eval.sh`).
- **combined_bt update.** Seeds 31337 / 2718 / 555: `combined_bt/verify/results.jsonl`
  (`combined_bt/verify/verify.sh`). Seed 8675309 (combined 6.22, bt 5.52 at 5.0, 5.84 at 5.5): no
  result file is kept; these values are in no file of the study. 48/48 at 5.58 KB and 22/24 at
  6.03 KB: `combined_bt/verify/robust.jsonl` (`combined_bt/verify/robust.sh`). 4.0 at 3/8:
  `combined_bt/runs/sweep.jsonl` (`combined_bt/runs/sweep.sh`, `combined_bt/runs/sweep2.sh`, `combined_bt/runs/sweep3.sh`, `combined_bt/runs/sweep_asym_sw.sh`). 3/128 vs 0/128 at small scale:
  `combined_bt/runs/stress.jsonl` (`combined_bt/runs/stress.sh`, `combined_bt/runs/stress2.sh`, `combined_bt/runs/stress_diag.sh`).
  831 / 47 vs 243 / 33: `combined_bt/runs/diag_5.0.log`. bt off reproduces combined:
  `combined_bt/runs/repro_check.log` (`combined_bt/runs/repro_check.sh`). First message, r1 and the
  remaining-gap table: the per-message fields of `combined_bt/runs/results.jsonl`
  (`combined_bt/runs/final.sh`, `combined_bt/runs/final_sw.sh`) and
  `combined_bt/verify/results.jsonl`, which agree to 0.01 KB.
- **Round 3.** The lever and stacked numbers on the verifiers' and builder's seeds: see `ROUND3.md`.
  The independent check on seeds 8675309 / 4242 (stacked 5.08 / 5.00 and 3.28 / 3.30, combined_bt
  5.52 / 5.65): no result file is kept, except the stacked symmetric seed-8675309 run repeated with
  the round-4 binary (`round4/runs/verify_independent.jsonl`, tag `r4bin_r3cmd_sym`).
- **Round 4.** `round4/runs/verify_independent.jsonl` (`round4/runs/verify_independent.sh`) holds
  the round-4 points, the honest rows of both rounds (field `h_KB`) and the stress rows. The
  round-3 flattering values on seed 4242 and the asymmetric round-3 values 3.280 / 3.297 are not in
  it (no result file is kept for them). Other round-4 numbers: see `ROUND4.md`.
- **Round 5.** See `../ROUND5.md` and `../fpdf/runs/INDEX.md`, which names the file and script
  behind each FP-DF number.

The costlayer commands in `costlayer/NOTES.md` (section 7, Reproduce) were first run in a copy of
the folder in `~/costlayer`; `costlayer/runs/run.sh` and `costlayer/runs/final{1,2,3,4,5}.sh` now
run from the repository and append to `costlayer/runs/results.jsonl`.
