# later: compact the tail messages and cut rounds (on top of combined_bt)

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`, and the verifier's re-runs in `verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

`sim.cpp` is a copy of `../combined_bt/sim.cpp` with opt-in additions (`later_*` flags). Nothing
outside this directory was modified. With every new flag off, the binary reproduces combined_bt
field for field (see "Reproduction" below).

## Bottom line

The tail is close to its floor in this protocol. Nothing I tried buys a large saving.
- **`later_pool=1` (smaller verification pool) is a clean but small byte win:** -0.026 KB
  symmetric (5.582 to 5.556 KB, -0.5%) and -0.003 KB asymmetric, with the same rounds, the same
  failure target and the same decoding.
- **`later_pq=2` (short-hash pre-queries) buys a few rounds for a few bits:** -0.17 rounds for
  +0.014 KB symmetric.
- **The clearly-fewer-rounds point needs combined_bt's own SW margin knob.** `sw_alpha=1.12`
  (+0.016 KB, -1.25 rounds) plus pool + pq2 gives **5.587 KB in 6.08 rounds**, against 5.582 KB in
  7.50 rounds for combined_bt. That is +0.1% bytes for -1.42 rounds. The SW knob supplies -1.25 of
  those rounds; pool + pq2 supply -0.17 rounds and pay back its bytes.

Final rows (seeds 7 / 13 / 424242, 8 trials each, 24/24 everywhere, 0 silent errors, 0 detected
failures). KB is the sum of the breakdown columns, i.e. `avg_total_best_KB` at 3 decimals:

| case | config | KB (7 / 13 / 424242) | mean KB | rounds (7 / 13 / 424242) | mean rounds | first | r1 | later res | verify | hash | SW msgs | end msgs | suspects |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sym | combined_bt best (my binary, flags off) | 5.608 / 5.507 / 5.630 | 5.582 | 7.12 / 6.75 / 8.62 | 7.50 | 2.802 | 1.739 | 0.699 | 0.326 | 0.016 | 1.42 | 0.96 | 46.0 |
| sym | **+ later_pool** | 5.581 / 5.487 / 5.599 | **5.556** | 7.12 / 6.75 / 8.62 | 7.50 | 2.802 | 1.739 | 0.699 | **0.300** | 0.016 | 1.42 | 0.96 | 46.0 |
| sym | + later_pool + later_pq=2 + later_end | 5.604 / 5.517 / 5.590 | 5.570 | 7.00 / 6.50 / 8.50 | 7.33 | 2.802 | 1.739 | 0.699 | 0.315 | 0.016 | 1.42 | 0.79 | 38.3 |
| sym | combined_bt + sw_alpha=1.12 (flags off) | 5.639 / 5.533 / 5.623 | 5.598 | 6.62 / 6.00 / 6.12 | 6.25 | 2.818 | 1.739 | 0.699 | 0.326 | 0.016 | 0.17 | 0.96 | 46.0 |
| sym | **pool + pq2 + end + sw_alpha=1.12** | 5.635 / 5.543 / 5.583 | **5.587** | 6.50 / 5.75 / 6.00 | **6.08** | 2.818 | 1.739 | 0.699 | 0.315 | 0.016 | 0.17 | 0.79 | 38.3 |
| asym | combined_bt best (flags off) | 3.589 / 3.582 / 3.618 | 3.596 | 4.88 / 5.62 / 5.88 | 5.46 | 2.791 | 0.688 | 0.072 | 0.030 | 0.016 | 1.17 | 0.79 | 4.2 |
| asym | **+ later_pool** | 3.586 / 3.579 / 3.614 | **3.593** | 4.88 / 5.62 / 5.88 | 5.46 | 2.791 | 0.688 | 0.072 | 0.026 | 0.016 | 1.17 | 0.79 | 4.2 |
| asym | + later_pool + pq2 + end | 3.587 / 3.579 / 3.614 | 3.593 | 4.88 / 5.50 / 5.88 | 5.42 | 2.791 | 0.688 | 0.072 | 0.027 | 0.016 | 1.17 | 0.75 | 4.2 |

LB is 2.02 KB (sym) and 2.03 KB (asym). Sym pool is 2.75x LB, the same as combined_bt to two
digits.

Breakdown columns (`b_*` keys in the JSON), which sum to the total:
- **first:** the SW first message, including NACK increments.
- **r1:** Bob's first residual, the coded residual only.
- **later res:** every other residual message plus the "residual is zero" message.
- **verify:** all suspect and pre-query hashes, counts, answer bits, overflow lists and pool
  announcements.
- **hash:** the 128-bit set hashes.

Rounds are split as total = decode messages (about 5) + SW msgs (2 per NACK) + end msgs (Alice's
end-game answer and/or Bob's verification).

`later res` is identical in every row (0.699 sym, 0.072 asym). None of the variants changes a
residual message: all the gains are in verification and in the number of end-game messages.
`r1` and `first` change only with the SW margin.

### Where the tail is (sym, combined_bt, seed 7, bits per run)

| message | residual bits | verification bits | content |
|---|---|---|---|
| r2 (Alice, after her first decode) | 3849 | 3 | full residual, ctx-coded on r1; it also gives Bob S_A exactly |
| r3 (Bob) | 1433 | 2115 | ~37 suspects x 57 bits (almost all true pairs: Alice's mirrors of Bob's round-1 false commits) |
| r4 (Alice) | 422 | 39 | answers + overflow list |
| r5 / r6 (rare) | ~45 | ~40 | |
| end game (final zero msg + final suspects + answers) | 0 | 495 | ~8 final suspects, nearly all true B\A elements |
| set hashes | | 128 | |

Per-decode diagnostics on seed 1 (`runs/diag.sh` with verbose=4) show the structure. The trace
`diag_susp.log` is not kept; its figures are these:
- **Bob's second decode (r3) misses exactly the floating candidates.** After that decode every
  remaining miss of Bob's is a candidate that sa_float deferred, namely 33 / 17 / 29 / 47 in four
  trials.
- **Alice's second decode is perfect in all trials.**
- **Bob's third decode commits the deferred elements and zeroes the residual.** About a third of
  them are still covered by S_A, so they become final suspects, and those cost the answer round.

So the tail is B0, A0, B1, A1, B2(zero) plus an answer round in ~95% of runs, plus SW NACKs. That
is about the minimum the deferral rule allows.

## Design of the levers

### 1. `later_pool=1`: match queries only against A_cov (kept; -0.026 KB)

A queried element v (a suspect, or a pre-query) is covered: all k of its rows have S_A >= 1, and
S_A is exactly Alice's commit count.
- **The restricted pool loses nothing.** If v is in A, then v is in A_cov = {a in A : all k rows
  covered by Alice's commits}. So Alice can match only against A_cov (about 2100 elements, against
  101000 in A), and a "no" is still exact.
- **The hash shrinks.** It is sized for the pool instead of |A|:
  b = ceil(log2(ns * 2^L / 1e-10)), with L = ceil(log2 |A_cov|). That is the same per-batch
  false-accept target as combined_bt, and it saves about 5 bits per suspect (56 to 51).
- **Cost.** Alice announces L in 5 bits on every message; this is counted.
- **No ordering issue.** Alice answers before she decodes, so her A_cov at answer time is computed
  from exactly the commits that produced Bob's S_A.
- Verification falls 0.326 to 0.300 KB (sym).

### 2. `later_pq=2`: short-hash pre-queries of deferred candidates (kept as the rounds option)

The final answer round exists because the candidates sa_float deferred are committed in Bob's
last decode while still covered.

**The mechanism.**
- With pq, Bob also pre-queries every candidate he deferred in this decode that stays covered
  under S_A minus the rows of this batch's own suspects. These are the predicted final suspects.
- **Pre-queries use a SHORT hash:** ceil(log2(2^L * later_pqf)) bits, about 17 bits at pqf = 32.
  Alice answers 1 bit each.
- **Only "no" is acted on.** "No" means no A_cov element matches, which is exact for the same
  reason as above. Bob then certifies and commits the element before his next decode, and it can
  never become a suspect.
- **"Maybe" is ignored.** This covers both a short-hash collision and a deferred candidate that
  really is in A (a mirror of one of Alice's transient ghosts). The candidate stays an ordinary
  candidate, so the regular full-hash suspect check still covers it. Safety is unchanged.

**Measured** (seed 1 tuning, then the eval seeds):
- **Seed 1:** end messages 1.00 to 0.62, rounds 6.62 to 6.25, +0.011 KB against pool.
- **Eval seeds:** end messages 0.96 to 0.79, rounds -0.17, +0.014 KB.

**Why it does not remove the answer round completely:**
- **(a) Wasted pre-queries.** About 70% of pre-queried candidates are mirrors of Alice's own
  ghosts (common elements). Alice drops those by herself in her next decode, so their pre-query
  bits are wasted. Bob cannot tell them apart from his true deferred elements: both show the same
  +1 pattern and the same coverage, because the ambiguity is exactly the residual's.
- **(b) The rest of the final suspects are not deferred candidates.** They are commits that Alice's
  second decode newly covers, or ones the bt search did not want at decode 1 (verbose trace
  `diag_pq3.log`, not kept: "not pre-queried").

Variants tried:
- **`later_pq=1`, full-length pre-queries:** -0.5 rounds for +0.13 KB, because every ghost mirror
  costs 57 bits.
- **`later_pq=3`, no coverage filter:** +0.05 KB for the same rounds.
- **`later_pqf` = 8 or 128:** no better.
- **`later_pq_llr`, which also pre-queries floating candidates by BP LLR:** no change.

### 3. `later_end=1`: skip Bob's empty end verification (kept; never fires here)

Suppose Alice's decode zeroes the residual and adds no new commit (and no pre-query was certified
and no "maybe" is pending). Then S_A only shrank since Bob's last check, so no element of Bob's
can be newly covered, and his verification message would be empty. Both sides know this, so the
message is skipped.
- It is correct by construction.
- It fired 0 times at full scale, because the protocol almost always ends with a Bob decode.

### 4. Negative: receiver-side Slepian-Wolf coding of later residuals (`later_diag=1`)

The idea was to code r2, r3 and later as LDPC syndromes decoded against the receiver's private
model of the new residual. The model is built from:
- its BP per-edge extrinsic beliefs q2c;
- its commits (committed elements are true with p = 0.95, and false commits are mirrored by the
  sender with p = 0.8);
- its old view row, through the noise model of its last decode;
- the sender's leftover as Poisson noise, with the true miss count, which is optimistic.

The first step was to measure the cross-entropy this model gives, before building any codec.

| r2 (Alice -> Bob), seed 1 trials | ctx coder (shipped) | model, no old-row conditioning | + old-row conditioning | best calibration (logit shift -1) |
|---|---|---|---|---|
| trial 0 | 3855 | 7030 | 4292 | 3814 |
| trial 1 | 4308 | 7368 | 4786 | 4463 |

(No result file is kept for this table or the figures below it; `runs/diag.sh` and
`runs/diag_cal.sh` can recompute them.)

Logit temperature 0.5 / 1.5 and shift +1 are all worse. r3 is about equal to ctx (1141 vs 1101).
r4's model is far worse, because the pair-revert bookkeeping is not modelled.

**Even the best-calibrated private model only ties the shared context coder**, before paying a SW
margin (about 8-10%), a plane hash and NACK rounds. Bob's own beliefs add essentially nothing
beyond r1, for two reasons:
- what he is confident about he has already committed (and that is already in r1);
- the uncommitted candidates' beliefs are weak and spread over ~50 candidates per row.

So r2's ~3.8 kbit is at the practical floor for per-row coding. Not built.

### 5. Negative: two-stage suspect hashes (`later_2s=1`)

The idea was to send a short hash per suspect, so that a "no" is exact. A match returns Alice's
extension bits, Bob confirms 1 bit later, and Alice reverts the pair at her next turn (pairs are
residual-neutral, so the delay should not hurt decoding).
- **Expected saving:** about 34 bits on each of the ~10 non-pair suspects per run.
- **Measured:** seed 1, 5.582 KB (same as base) but 7.00 rounds (+0.38). The delayed reverts keep
  S_A covered one more turn, so suspects grow from 46.6 to 71. The end game also needs a confirm
  message (end msgs 1.00 to 1.38).
- **With pq2:** 5.623 KB, 7.00 rounds.
- **Not kept.**

### 6. Not tried / rejected on analysis

- **Folding or fresh small sketches for later messages (protocol/'s idea).** Alice's r2 cannot be
  folded: its full-length form is what gives Bob S_A exactly, which the containment check needs
  on all l rows. On a fold onto ~8 rows per remaining element, Alice's ~1050 commits cover every
  folded row, so the test becomes useless.
  Bob's later messages (r3, r5) could be folded, but then Alice no longer knows the full residual.
  - Her next message would have to carry M dx_A as a position-coded sparse vector, about 900 bits
    against the 422 bits r4 costs now with ctx(r3) context.
  - Net saving: at most ~0.04 KB, with stall risk. Not built.
- **Exploiting exact dA / dB.** With residual zero, any pair set P gives |x_B| = dB + |P|, so
  known dB would make verification free. dA and dB are a sizing convention of the simulator, not
  information a real party has (|A| - |B| = dA - dB is all it has, and pairs are invisible to
  it). This was deliberately not used.
- **Shorter hashes with "collision recovery".** If Alice applies Bob's revert using her matched
  element's rows, a collision creates a phantom (Rev(a) - Rev(v)) in the shared residual that
  neither party can see or undo. If instead each party applies its own revert, the half pairs cost
  ~5 nonzero rows per pair in the residual. Either way it does not pay unless the failure target
  is relaxed, so the target was kept.
- **SW NACK rounds (0.17-1.42 rounds per run)** are first-message rounds. The known
  `sw_alpha=1.12` knob is the only lever used for them.

## Reproduction (flags off = combined_bt, field for field)

- **`repro_check.sh` (`repro_check.log`): ALL IDENTICAL.** It builds combined_bt/sim.cpp and
  later/sim.cpp and compares all 108-109 JSON keys except `avg_secs` (per_msg included) on 4
  configurations:
  - bt stack, small scale, seed 3;
  - jd stack, small scale, seed 4;
  - default baseline flags, small scale;
  - asym bt stack, full scale, seed 13.
- **`compare_stored.py`: ALL IDENTICAL.** It compares my binary's flags-off final rows against
  combined_bt's stored `../combined_bt/runs/results.jsonl` rows (`sym_btp`, `sym_btp_sw112`, `asym_btp`) on seeds 7,
  13 and 424242: 9 rows, all 111 keys.

## Small-scale stress (n=20000, dA=dB=200, ratio 5.5, 64 trials x seeds 5, 6; `stress.jsonl`)

`st_pq2_pqf1` uses pqf=1 and pq=3, so that most pre-queries get "maybe" or collide and the
maybe/no paths are exercised heavily.

| config | ok | silent | detected | rounds | KB | verify | end msgs |
|---|---|---|---|---|---|---|---|
| flags off (combined_bt) | 128/128 | 0 | 0 | 7.80 | 1.215 | 0.049 | 0.71 |
| pool + pq2 + end | 128/128 | 0 | 0 | **7.31** | **1.213** | 0.046 | **0.22** |
| pool + pq3, pqf=1 (heavy-collision stress) | 128/128 | 0 | 0 | 7.63 | 1.218 | 0.051 | 0.54 |

At small scale pq2 works as intended: end messages fall 0.71 to 0.22 and rounds fall by 0.5, at
no byte cost. It works better here because fewer of Alice's ghost mirrors are pre-queried and
fewer final suspects arise outside the deferred set. No silent errors or detected failures, and
`missed_total` = 0.

## Files and commands

- **Code:** `sim.cpp`.
- **Runners** (`runs/`):
  - `build.sh` (into WSL `/tmp/cs/later/sim`), `run.sh` (one tagged JSON line);
  - `tune.sh` (seed-1 tuning, appends to `explore.jsonl`);
  - `final.sh` (evaluation seeds, `results.jsonl`), `stress.sh` (`stress.jsonl`),
    `repro_check.sh` (`repro_check.log`);
  - `diag.sh` and `diag_cal.sh` (verbose=4 / later_diag=1 diagnostics; they print to the
    terminal).
  - Verifier: `verify/verify.sh` (`verify/results.jsonl`, checked by `verify/check.py`).
- **Results** (`runs/`): `results.jsonl`, `explore.jsonl`, `stress.jsonl`, `repro_check.log`.
- **Tools:** `compare.py`, `compare_stored.py`, `summarize.py` (final table:
  `python ../summarize.py`; seed-1 table: `python ../summarize.py explore.jsonl`), `show.py`.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the printed summaries and the verbose diagnostic logs (not kept; the
  summaries are printed again by `summarize.py`).
  The seed-1 batch scripts batch1-4.sh are not kept either; their rows are in `explore.jsonl`.

Commands, from inside `runs/` in WSL:

```bash
bash build.sh; bash repro_check.sh; bash final.sh; bash stress.sh
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
# fewest bytes, symmetric (5.556 KB, 7.50 rounds); asym: dA=200 dB=2000 ratio=4.5 max_rounds=40 (3.593 KB)
sim n=100000 dA=1000 dB=1000 k=5 trials=8 matrix=uniform ratio=5.0 $STK later_pool=1
# fewest rounds at ~equal bytes, symmetric (5.587 KB, 6.08 rounds)
sim n=100000 dA=1000 dB=1000 k=5 trials=8 matrix=uniform ratio=5.0 ${STK/sw_alpha=1.08/sw_alpha=1.12} later_pool=1 later_pq=2 later_end=1
```

## Caveats

- **Small effects.** These are 8 trials x 3 seeds. The pool saving is deterministic in sign (it
  only shortens hashes), while the pq2 round gain (-0.17) is within seed spread.
- **Tuning.** pqf, the pq2 filter and the model calibration were looked at on seed 1 only.
- **Inherited conventions:**
  - both parties know dA and dB, which is used only for sizing, as before;
  - averages cover successful trials only;
  - the FINISHED rule is a simulator convention;
  - hash false-accepts at full length are simulated by real hashing (they never occur).
- **Short pre-query hashes are real.** They are simulated by real hashing: collisions happen and
  only produce "maybe".
- **Receiver-model cross-entropies use the true sender miss count** (oracle), so the negative
  result is if anything optimistic for SW.
