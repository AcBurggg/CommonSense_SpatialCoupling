# r1sw: coding Bob's first residual r1 with what Alice knows

*Layout (2026-11-23): code and notes are in this folder, scripts and result files in `runs/`, and the verifier's re-runs in `verify/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

`sim.cpp` is a copy of `../combined_bt/sim.cpp` with two opt-in additions:
- `r1sw=1`: Slepian-Wolf coding of r1 with a joint decoder (Alice's set-BP + LDPC syndromes).
  **This is a negative result.**
- `r1clip=1`: Bob sends a clipped r1, and the protocol tracks the part Alice does not hold.
  **This is the lever that pays.**

With both off, the binary reproduces combined_bt field for field. Nothing outside this directory
was modified.

## Bottom line

Final runs: seeds 7, 13 and 424242, 8 trials each, so 24 instances per row. The reference row is
combined_bt's best command run from the combined_bt binary.

| case | scheme | ok | silent | KB | x LB | rounds | first | r1 | r2 | later + verif |
|---|---|---|---|---|---|---|---|---|---|---|
| sym (LB 2.02) | combined_bt | 24/24 | 0 | 5.582 | 2.76 | 7.50 | 2.802 | 1.739 | 0.476 | 0.566 |
| sym | **+ r1clip=1** | 24/24 | 0 | **5.441** | **2.69** | 7.54 | 2.802 | **1.614** | 0.464 | 0.561 |
| asym (LB 2.03) | combined_bt | 24/24 | 0 | 3.597 | 1.77 | 5.46 | 2.791 | 0.688 | 0.066 | 0.052 |
| asym | **+ r1clip=1** | 24/24 | 0 | **3.503** | **1.73** | 5.46 | 2.791 | **0.611** | 0.050 | 0.052 |

- **Every seed improves:**
  - sym 5.608 / 5.508 / 5.630 becomes 5.470 / 5.371 / 5.483, which is -0.14 KB (-2.5%);
  - asym 3.590 / 3.581 / 3.619 becomes 3.490 / 3.498 / 3.521, which is -0.09 KB (-2.6%).
- **Rounds:** unchanged, except +1 message in one sym seed-13 trial.
- **Failures:** 0 silent errors and 0 detected failures on every row.
- **Column definitions:**
  - "r1" is Bob's first residual message, including its verification bits and the 16-bit clip
    header.
  - "r2" is Alice's first message.
  - "later + verif" is everything after r2: residuals, S_A suspects and answers, the final
    message and the set hashes.
- **The joint Slepian-Wolf coder (r1sw=1) never beat the plain coder.** Its best was 1.745 KB
  against 1.741 KB raw, with 90% of the rows doped. Without doping it cost 1.92-2.37 KB. See the
  section below.

## Lever 1 (negative): Slepian-Wolf syndromes of r1 decoded jointly with Alice's set

### What Alice can and cannot compute

r1 = y - M x_B_hat (mod 8), and y = M1_B - M1_A. Alice's view of it is

    w = -r1 = M x_A* - M L   (mod 8)

The two terms are:
- x_A* is Alice's uniques plus the common elements that Bob falsely committed. These are
  elements of A, so they share the k-structure of her own candidates.
- L is Bob's undecoded uniques. Alice knows nothing about them, so to her they are Poisson noise.

Alice knows A, M and M1_A, but not M1_B. So r1 + M1_A = M1_B - M x_B_hat is not computable
by her. Her only side information is the k-structure of her candidates, and M1_A gives no usable
per-row context (Bob holds M1_A only mod 8, and M1_A mod 8 is nearly uniform at about 50 elements
per row).

### Bound

Genie diagnostic: `avg_r1_genie_*`, which uses ground truth for printing only. On the seed-1
instances:
- H(r1 | true x_A*) = 0.50 KB, which is Bob's leftover noise as Alice sees it;
- log2 C(|A|, |x_A*|) = 1.06 KB.

So H(r1 | A) <= 1.56 KB - H(x_A* | r1, A), against 1.741 KB for the context coder. The slack is
at most about 0.18 KB plus Alice's posterior entropy, which is small: she decodes 994 of 1000 from
r1. That is far less than the 1.0-1.3 KB the report estimated. The reason is that Bob's
undecoded elements are exactly the ones masked by Alice's -1s, so r1 is already lower-entropy
than an iid Skellam model: 1.39 bits/row measured, against 1.58 bits/row iid.

### Coder (`r1sw=1`, `r1_sw_code`)

**Message.** Bob sends, for each bit plane p of a_j = w_j mod 8:
- the syndrome of a near-regular LDPC code, using the first message's construction with
  dv=3 / f2 / fh / dmax and nodup;
- the rate is m_p = r1_a[p] * H_p * l, where H_p is the empirical iid conditional plane entropy,
  which Bob computes from r1;
- a 32-bit plane hash;
- a header of 75 bits: Alice's exact noise mass T, the three lengths and a selector.

**Decoder.** Alice runs one factor graph:
- her candidate variables;
- cyclic mod-8 row factors with an *unknown* row value, using the forward/backward recursion
  of combined_bt's BP with the backward pass started from rho_j(a);
- the three planes' parity checks.

PF_j(a) gives each bit its channel LLR. **NACK:** a 3-bit plane mask, after which Bob adds
r1_inc * l checks to each failing plane; every NACK and increment costs 2 messages. **Doping
(`r1_dope`):** a fraction of the rows is sent exactly first, to open the decoder.

### Results (seed 1, 2 trials, `r1_only=1`; `jointsw.jsonl`, written by `stress.sh`; its printout jointsw.log is not kept)

| config | r1 KB (raw ctx coder: 1.741) | NACKs | extra messages |
|---|---|---|---|
| r1_a = 0.8 | 2.374 | 22.5 | 45 |
| r1_a = 0.9 | 2.180 | 12.0 | 24 |
| r1_a = 1.0 | 1.987 | 3.5 | 7 |
| r1_a = 1.05 | 2.011 | 2.5 | 5 |
| r1_a = 1.1 | 1.921 | 0 | 0 |
| dope 0.8 + a 0.9 | 1.758 | 2.0 | 4 |
| dope 0.9 + a 0.9 | 1.745 | 0 | 0 |

**Mechanism: the turbo tunnel is closed.** Trace with `verbose=2`:
- **No doping:** the set side stays at TP 0 at every rate up to 1.05 x H_iid. The LDPC soft
  output below its own threshold is mush, and set-BP turns mushy rows into mushy rows. The coder
  then works only as a plain LDPC SW code, which costs about 10% over the iid entropy and about
  20% over the context coder.
- **Doping rows.** Set-BP alone from the doped rows recovers TP 225 / 458 / 598 / 777 of 1047
  at 60 / 75 / 83 / 90% doping. On the rows that were not sent, its prediction is still wrong on
  23% of the plane-0 bits even at 90%.
- **Why.** Alice's decoder is close to its own threshold on the *full* r1: r1 carries about
  10.1 kbit of set information for 8.4 kbit needed, which is only 20% excess. Practical BP cannot
  harvest the remaining information-theoretic slack.

The same argument rules out the same trick for r2. Bob's side information about Alice's commits
is per row only (r1), which the context coder already uses; Bob cannot exploit the k-structure of
A\B, whose elements he does not know.

## Lever 2 (positive): Alice does not need Bob's noise (`r1clip=1`)

### Idea

On rows where r1 > 0, Bob's undecoded mass exceeds Alice's. Alice has no commits yet, so such a
value is pure Bob noise and tells her almost nothing about her own set:
- if x = 1 she needs N >= 1;
- if x = 0, anything goes;
- that is the same evidence as an r1 = 0 row.

But the sender, Bob, knows exactly where these rows are.

**What Bob sends.** r1 with residues {1, 2, 3} sent as 0, plus a 16-bit sum of the clipped part U
(pos1). The sum keeps Alice's exact noise mass and her "residual is zero" test exact.

**How Alice decodes.** The rows she received as 0 are decoded as ambiguous: her view residue is
in {0, 7, 6, 5}.
- In BP, the cyclic check sums over the allowed residues.
- In the bt search, the likelihood of an ambiguous row is g_j(c) = log sum_{a in set}
  Poi-alias(c - a).
- For such rows the dfs deficit is the minimum over the set, which is 0.

**How the protocol continues.** Alice no longer holds r1, so she cannot form r2 = r1 + S_A.
- She sends what she holds, r2 - U = clip(r1) + S_A, which is in effect her commit counts.
- Bob adds U back. He therefore always holds the exact residual, so the S_A containment check,
  sa_float and the overflow list are unchanged.
- Every later context coder uses only vectors Alice holds: residual - U at that time (`Uhist`).
- From Bob's next exact message on, everything is as before.

Generalisation `r1clip=3`: clip every Bob message, on rows where S_A = 0 (which Bob knows). It is
identical to 1, because later positive rows almost always carry S_A >= 1.

### Mechanism, measured

Seed 1, sym 5.0 (r1 histogram, `verbose=1`):
- r1 in {+1, +2} occurs on only 148 of 10000 rows;
- clipping still saves about 1030 bits of r1 (13886 to 12856 bits with the context coder);
- it also makes r2 cheaper (0.476 to 0.464 KB);
- Alice's first decode is unaffected (rounds unchanged).

The asymmetric case gains the same way (r1 0.688 to 0.611, r2 0.066 to 0.050).

### Seed-1 tuning (`explore.jsonl`, rows `s1_*` and `s2_*`; the printouts sweep1.log and sweep2.log are not kept; 8 trials, all 8/8, 0 silent)

| case | config | KB | rounds | r1 | r2 |
|---|---|---|---|---|---|
| sym | ratio 5.0, combined_bt stack | 5.58 | 6.62 | 1.739 | 0.490 |
| sym | ratio 5.0, r1clip=1 | **5.44** | 6.75 | 1.611 | 0.482 |
| sym | ratio 5.0, r1clip=3 | 5.44 | 6.75 | 1.611 | 0.482 |
| sym | ratio 5.0, r1clip=2 (also merges r1 in {-2,-3,-4}) | 5.67 | 7.25 | 1.543 | 0.544 |
| sym | ratio 4.75, r1clip=1 | 5.48 | 8.12 | 1.566 | 0.527 |
| sym | ratio 5.5, r1clip=1 | 5.65 | 6.88 | 1.691 | 0.457 |
| asym | ratio 4.5, stack | 3.60 | 4.38 | 0.694 | 0.074 |
| asym | ratio 4.5, r1clip=1 | **3.50** | 4.38 | 0.609 | 0.058 |
| asym | ratio 4.5, r1clip=3 / 2 | 3.50 / 3.50 | 4.38 | 0.609 / 0.611 | 0.058 / 0.059 |
| asym | ratio 5.0 / 4.0, r1clip=1 | 3.61 / 3.64 | 3.75 / 9.12 | 0.633 / 0.600 | |

- **The optimum ratio does not move.** It stays at 5.0 sym and 4.5 asym.
- **r1clip=2 hurts.** Merging Alice's own large counts saves 0.07 KB of r1 but costs her decode
  more: +0.06 KB r2, +0.3 KB later, +0.5 rounds. Only Bob's noise is free to drop.

### Small-scale stress (n=20000, dA=dB=200, ratio 5.0, 64 trials; `stress.jsonl`)

| seed | combined_bt stack | + r1clip=1 |
|---|---|---|
| 5 | 62/64, 2 detected, 0 silent, 1.20 KB | 64/64, 0 silent, 1.17 KB |
| 6 | 63/64, 1 detected, 0 silent, 1.20 KB | 63/64, 1 detected, 0 silent, 1.17 KB |

## Reproduction check

- **Small scale** (`repro_check.sh`, `repro_check.log`). It covers 4 configs:
  - the bt stack, sym;
  - the jd stack;
  - the bt stack, asym-like;
  - baseline BP.

  Every one of combined_bt's 110-111 keys is **ALL IDENTICAL**, except avg_secs.
- **Full-scale final seeds** (`final_repro.log`). The sym and asym ref rows (combined_bt
  binary) and repro rows (this binary, flags off) on seeds 7, 13 and 424242 are **ALL
  IDENTICAL**, 6 of 6 configs.
- **The reference reproduces combined_bt's published numbers:** sym 5.61 / 5.51 / 5.63 and
  asym 3.59 / 3.58 / 3.62.

## Honesty / accounting

- **What each party uses.**
  - Bob clips using r1, which he holds, and S_A, which he holds exactly.
  - Alice decodes using only the clipped values, the 16-bit sum and her own commits.
  - Bob always holds the exact residual: he adds U back to Alice's messages.
  - Ground truth is used only in success checks and in the genie / verbose diagnostics.
- **Context coders** use only vectors both parties hold: residual - U_{t-1} and prev - U_{t-2}.
- **Everything is counted.** The clip header (16 bits per clipped message) is included. r1sw
  counts its syndromes, hashes, its 75-bit header, its 3-bit NACKs and the increments, with 2
  messages per NACK.
- **Inherited conventions are unchanged:** both parties know dA and dB, KB averages cover
  successful trials, plane hashes are emulated by truth comparison, and so on.

## Caveats

- **The sample is small.** 24 instances per final row cannot certify the 1e-7 target, and
  ratio 5.0 sym is at the edge (see combined_bt's stress).
- **Seeds 7 / 13 / 424242 are not fresh.** combined_bt also reported on them, but nothing in this
  directory was tuned on them. The only choice made on seed 1 was r1clip=1 vs 2 / 3 and the ratio.
- **The r1sw tables use 2 trials of seed 1.** The negative verdict rests on the decoder trace
  (set-BP TP 0 with no doping) and on the bound, not on precision.
- **Run time.** r1clip makes Alice's first BP about 1.6x slower, because ambiguous rows sum over
  4 residues.

## Files / reproduce

Files:
- Code: `sim.cpp`.
- Runners (`runs/`): `build.sh`, `run.sh` (one tagged JSON line), `repro_check.sh`, `sweep1.sh`,
  `sweep2.sh`, `final.sh` and `final_all.sh`, `stress.sh`; the verifier's `verify/verify.sh` and
  `verify/robust.sh`.
- Results (`runs/`): `results.jsonl` (final seeds), `explore.jsonl` (seed-1 tuning),
  `stress.jsonl`, `jointsw.jsonl`, `repro_check.log`, `final_repro.log`; `verify/results.jsonl`
  and `verify/robust.jsonl` (verifier, fresh seeds).
- Tools: `summarize.py` (final table), `show.py` (one line per row), `compare.py` (field-for-field
  check), `verify/summ.py`.
- Development runs, logs and duplicates were removed on 2026-11-23; their outcomes are in the
  text. Here that is the `show.py` printouts (logs) and the printed summary (not kept;
  `python ../summarize.py results.jsonl` prints it again).

Commands, from inside `runs/` in WSL:

```bash
bash build.sh                 # -> WSL /tmp/cs/r1sw/sim (+ combined_bt if missing)
bash repro_check.sh           # flags off == combined_bt (repro_check.log)
bash sweep1.sh; bash sweep2.sh  # seed-1 tuning (explore.jsonl)
bash final_all.sh             # repro check + seeds 7 / 13 / 424242 (results.jsonl)
bash stress.sh                # small-scale stress + joint-SW diagnostics (stress.jsonl, jointsw.jsonl)
python3 ../summarize.py results.jsonl   # final table
```

Best commands (append `r1clip=1` to combined_bt's best):

```bash
sim n=100000 dA=1000 dB=1000 k=5 trials=8 matrix=uniform ratio=5.0 ctx=1 first=sw sethash=1 sw_dv=3 \
  sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 \
  sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 r1clip=1
# asymmetric: dA=200 dB=2000 ratio=4.5 max_rounds=40, same flags
```
