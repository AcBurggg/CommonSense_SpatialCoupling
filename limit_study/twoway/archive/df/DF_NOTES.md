# Two-way: analysis behind "decode-then-forward" (lead's notes, 2026-11-17)

*Layout (2026-11-23): this note sits with the code of `twoway/archive/df` (results of this method: `NOTES.md`); scripts and result files are in `runs/`. Commands are run from inside `runs/`, with the tools of the folder called as `python ../<tool>.py`; development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

Notation: `a = |A\B|`, `b = |B\A|`, `n = |A∩B|`, `L_a = log2 C(n+a, a)`, `L_b = log2 C(n+b, b)`,
LB = `L_a + L_b`. Symmetric test case: a = b = 1000, n = 100000, LB = 2.02 KB (`L_a = L_b = 1.01 KB`).

## 1. What a linear sketch can and cannot do in two-way

Alice's sketch is a function of A only, so `y = M1_B - M1_A = M 1_{B\A} - M 1_{A\B}`. For Bob the
second term is noise that he cannot enumerate (those elements are outside B).

Information accounting for a message from Alice with l rows and k ones per column (ideal
Slepian-Wolf coding, so the message costs the entropy of what Bob does not know):

- cost per row = `H(Skellam(k b / l, k a / l))`;
- information Bob can use per row <= `H(Skellam) - H(Poisson(k a / l))`.

In the low-density limit (few hits per row) the +1 and -1 hits rarely collide, so
`cost ≈ L_b + (description of where Alice's a elements hit)`, and the second term is about
`L_a + (k-1) * 1.44 * a` bits. So a first message that lets Bob decode everything costs about

    L_b + L_a + 1.44 (k-1) a        (ideal decoder, ideal Slepian-Wolf)

Checked against exact entropies for a = b = d: k=2 gives 17.7 d bits, k=3 gives 19.4 d bits,
k=4 gives 21.0 d bits (L = 8.09 d). Higher density is worse: at λ = 0.5 per side only 33% of the
bits are useful to Bob; at λ = 0.1, 46%; the limit is 50%.

Then Bob knows A∩B and one more clean one-way message of about `L_a` lets Alice finish. Total:

    ideal "decode-then-forward" = L_b + 2 L_a   (the party with fewer unique elements sends first)

= 1.5 x LB for the symmetric case, 1.13 x LB for a : b = 1 : 10. Strict alternation in small steps
is worse in this idealised model (2 x LB in the limit of infinitesimal steps): a message is only
as efficient as `receiver's unknowns / (receiver's + sender's unknowns)` at the time it is sent.
So: **make the first message big enough that Bob gets nearly everything, then send short,
re-sized messages**, rather than many residual exchanges.

## 2. Why Bob can never decode 100% in one shot

`df_probe.cpp` (ideal SW, plain BP + greedy clean-up, a = b = 1000) (runs: `runs/df_probe1.jsonl`, made by
`runs/df_probe1.sh`):

| k | l / b | first-message entropy | missed | false positives |
|---|---|---|---|---|
| 3 | 16 | 2.52 KB | 83 | 77 |
| 3 | 20 | 2.78 KB | 36 | 30 |
| 3 | 24 | 3.00 KB | 15 | 13 |
| 4 | 16 | 2.93 KB | 43 | 41 |
| 4 | 20 | 3.26 KB | 13 | 11 |

missed ≈ false positives because of an exact symmetry: if a true element t has j of its k rows
cancelled by Alice's noise and a common element f covers t's other k-j rows, swapping t for f
leaves the likelihood unchanged. With j = k-1 there are about `k n / l` such f for every such t,
so a fraction of roughly `k λ_a^(k-1)` of Bob's elements is information-theoretically undecodable
from this message. A short clean-up exchange is therefore unavoidable; the aim is 3 messages.

## 3. What the existing simulator (round4) does with bigger first messages

`runs/peek2_r4.jsonl` (seed 5, 4 trials, round4 stacked flags, bt decoder). `first_dec` = true/false
commits out of 1000 in each party's first decode. [The script is `runs/peek2_r4.sh`; it uses the round4 binary built from
`../round4/sim.cpp`.]

| k | ratio | l | total KB | rounds | first KB (ideal) | planes 0/1/2 KB | r1 KB | later | Bob first | Alice first |
|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 6.125 | 12250 | 5.00 | 6.25 | 2.76 (2.60) | 1.54 / 1.05 / 0.17 | 1.55 | 0.57 | 834 / 43 | 972 / 45 |
| 4 | 7 | 14000 | 5.26 | 7.0 | 3.03 (2.80) | 1.75 / 1.12 / 0.16 | 1.65 | 0.44 | 880 / 37 | 989 / 34 |
| 4 | 8 | 16000 | 5.63 | 7.75 | 3.33 (3.00) | 2.00 / 1.19 / 0.14 | 1.76 | 0.35 | 912 / 35 | 998 / 29 |
| 4 | 9 | 18000 | 5.86 | 8.25 | 3.62 (3.18) | 2.25 / 1.24 / 0.13 | 1.85 | 0.26 | 942 / 22 | 999 / 18 |
| 3 | 8 | 16000 | 5.15 (3/4 ok) | 10 | 3.06 (2.58) | 2.00 / 0.97 / 0.08 | 1.43 | 0.56 | 844 / 45 | 938 / 49 |
| 3 | 10 | 20000 | 5.42 (3/4 ok) | 8 | 3.56 (2.84) | 2.50 / 0.99 / 0.07 | 1.57 | 0.26 | 922 / 17 | 989 / 7 |
| 5 | 8 | 16000 | 5.93 | 6.0 | 3.56 (3.33) | 2.00 / 1.34 / 0.21 | 2.04 | 0.22 | 963 / 15 | 1000 / 15 |

Three inefficiencies stand out:

1. **Plane 0 of the Slepian-Wolf first message is sent raw** (1 bit per counter). At low density
   the low bit is far from uniform (P(odd) ≈ 0.25 at k=3, ratio 10), so the message is 25% above
   its entropy (3.56 vs 2.84 KB). Coding plane 0 as an LDPC syndrome too would bring a k=3,
   ratio-10 first message to about 3.0 KB.
2. **r1 is a full-length residual.** Its cost grows with l (1.55 → 2.04 KB) although Alice's task
   does not: she must find ~1000 + (Bob's false positives) elements against the light noise of
   Bob's misses, which needs about `L_a` x (decoder overhead) ≈ 1.2-1.4 KB. A folded or fresh,
   re-sized message 2 would save 0.2-0.8 KB depending on l.
3. **Too many rounds.** After two messages both parties are within a few percent of done when the
   first message is big (k=5, ratio 8: Bob 963/15, Alice 1000/15), yet the protocol then spends
   4+ further residual rounds. A final clean-up (Bob's ~40-80 misses, ~15-45 hallucination pairs)
   should fit in one message each way.

Estimated total for a 3-4 message protocol with these fixed: about 4.5 KB (2.2 x LB) versus
5.06 KB in 6.75 rounds today.

Cost model for Bob's commit threshold in such a protocol: a miss is expensive (it is noise in
Alice's decode, roughly 30 bits in a dense sketch or 11 bits in a low-density one, plus ~15-18
bits to find it later); a false positive is cheaper (Alice just decodes one more element, ~8-12
bits, plus ~5-20 bits to resolve the hallucination pair).
