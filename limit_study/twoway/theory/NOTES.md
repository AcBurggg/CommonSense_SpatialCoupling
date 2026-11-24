# What the two-way limit really is

*Layout (2026-11-23): code (`ic_and.py`, `staircase.py`) and this note are in this folder; their outputs are in `runs/`. Commands are run from inside `runs/`, with the tools called as `python ../<tool>.py`. Development runs and logs were removed after a review, so a file marked not kept is not in the folder.*

Written 2026-11-19. Scripts: `ic_and.py` (exact limit), `staircase.py` (best cost for a given number of
messages). Outputs: `runs/ic_and.out`, `runs/staircase.out`.

## Summary

- The bound we have been measuring against, eq. (6) of the CommonSense paper
  (`log2 C(|A|,a) + log2 C(|B|,b)`), **cannot be reached by any two-way protocol** when both sides hold
  unique elements, no matter how many rounds it uses.
- The exact limit is known. Set intersection over a universe is one AND per universe element, and the
  exact information complexity of AND was computed by Braverman, Garg, Pankratov and Weinstein
  ("From Information to Exact Communication", ECCC TR12-171, STOC 2013). In our regime (huge universe,
  few unique elements) their formula reduces to

      limit = eq.(6) + (2 m + m ln(M / m)) / ln 2   bits,     m = min(a, b),  M = max(a, b).

  For a = b that is 1.44 bits (one nat) for every unique element, on top of eq. (6).
- In units of eq. (6):

  | case | eq. (6) | true limit | ratio |
  |---|---|---|---|
  | 1000 vs 1000, 100k common (the instance of the two-way tables) | 2.022 KB | 2.384 KB | **1.179x** |
  | 1000 vs 1000, 1M common | 2.851 KB | 3.213 KB | **1.127x** |
  | 10000 vs 10000, 1M common | 20.23 KB | 23.84 KB | 1.178x |
  | Ethereum 1/100 shape (3,403 vs 5,701) | 12.20 KB | 13.74 KB | 1.127x |
  | Ethereum one-day pair (340,292 vs 570,128) | 1220.1 KB | 1374.5 KB | **1.127x** |
  | Ethereum fifty-day pair (5,636,348 vs 16,885,834) | 16,616.7 KB | 19,764.9 KB | 1.190x |

- The extra term per unique element is fixed, while eq. (6) per unique element grows with the number of
  common elements. So the ratio is larger for instances with fewer common elements per unique one.
- The limit needs infinitely many rounds. With few messages the floor is higher (table below).
- The one-way case is not affected: with a = 0 the extra term is zero and eq. (6) is the true limit.

## Why eq. (6) is not reachable

Write X for Alice's set, Y for Bob's, f for the intersection and P for everything said. For any protocol
that is always right,

    bits sent >= I(P; X | Y) + I(P; Y | X)
              = H(f | Y) + H(f | X)  +  I(P; X | Y, f) + I(P; Y | X, f)
              =      eq. (6)         +                leak

The first part is what each side must learn. The second part, the leak, is what Bob learns about
Alice's unique elements beyond "they are not mine" (and the same for Alice). A protocol reaches eq. (6)
only if it leaks nothing, and AND cannot be computed without leaking: to show Alice that an element of
hers is missing on his side, Bob has to exclude it, and he does not know which elements to exclude
unless Alice has first told him something about where her elements are.

Every protocol in this project fits this accounting, and the leak is exactly the waste we kept finding:

| protocol | what leaks | size of the leak |
|---|---|---|
| FP-DF | fine fingerprints of Alice's unique elements reach Bob, who sends them back | a * (log2(c\|A\|/a) + 1.44) bits before coding loss |
| C2F | coarse cells of Alice's unique elements reach Bob | a * log2(e * M1/a) bits, plus hidden pairs |
| ideal, unlimited rounds | (see below) | (2m + m ln(M/m)) / ln 2 bits |

## The optimal protocol and what it looks like in our terms

The optimal protocol in the paper is a "buzzer": a clock runs from 0 to 1; a party that does NOT hold
the element presses at a random time; whoever presses first ends the game for that element. In set
terms: both parties reveal, in tiny alternating steps, ever finer supersets of their sets (equivalently:
they exclude an ever larger part of the universe). An element that the other side excludes is known to
be unique, and its owner stops refining it. That is coarse-to-fine with infinitely many levels and the
two sides moving in step.

In the sparse limit the leak of such a protocol can be written down directly. Let e be the fraction of
non-elements that Alice has not yet excluded, f the same for Bob (both start at 1):

- when Alice refines from e to e', Bob finds a fraction (e - e') of his unique elements, and Alice
  learns ln(1/f) nats about each of them;
- when Bob refines from f to f', Alice finds a fraction (f - f') of hers, and Bob learns ln(1/e) nats.

Moving in step (e = f all the way) gives 1 nat per unique element, which is the formula above.
A count-per-cell sketch with M cells is one such step with e = (unique elements)/M, plus one extra nat
per exposed element because the sketch pins the element to a cell (a subset choice) instead of only
thinning out the universe. Hash-based sketches cannot avoid that extra nat: they would need false
positives that the receiver cannot tell from real elements, which costs either the same bits or a
filter with essentially zero slack decoded jointly (analysed, not practical).

## Best possible cost for a given number of messages

`staircase.py` finds the optimal levels by dynamic programming. "Messages" counts the messages that
carry sketches; real protocols add one or two short ones for leftovers and the final hashes.
The last message has to identify what is left with a T-bit check; its strength matters for short
protocols. Values are in units of eq. (6).

Ethereum one-day shape, 24-bit final identification:

| sketch messages | ideal | count-per-cell sketches | corresponds to |
|---|---|---|---|
| 2 | 1.84x | 1.89x | (FP-DF sends a 12.7-bit level first: 1.49x, and needs a third) |
| 3 | 1.218x | 1.271x | C2F |
| 4 | 1.160x | 1.220x | |
| 5 | 1.144x | 1.209x | |
| 6 | 1.137x | 1.205x | |
| 8 | 1.132x | 1.202x | |
| unlimited | 1.127x | about 1.20x | |

1000 vs 1000 with 1M common: 3 messages 1.241x / 1.308x, 4 messages 1.168x / 1.245x, 5 messages
1.148x / 1.230x. With 100k common: 3 messages 1.340x / 1.434x, 4 messages 1.238x / 1.345x, 5 messages
1.209x / 1.325x.

Reading the table:
- Three sketch messages (coarse, fine back, fine forward) already come within 0.09 of the absolute
  limit; every further message buys about 0.01-0.05. Going past C2F in message count is not worth it.
- With cell sketches the floor is about 1.20-1.22x however many messages are used.
- The party with fewer unique elements should speak first (as FP-DF and C2F already do).

Caveats: the numbers for a finite number of messages are optimal among protocols whose messages
exclude elements (every sketch, filter or hash exchange is of that kind); the paper proves the
unlimited-round value for all protocols and that r rounds cost Theta(1/r^2) more per copy. Exotic
messages that mix private randomness into non-conclusive signals could shave a little off the
finite-message values; they cannot go below 1.127x.

## Where our protocols stand against the true limit

| protocol | messages | measured (eq. 6 units) | of the true limit | of the floor for its kind |
|---|---|---|---|---|
| paper CommonSense, Ethereum | 5 rounds | 4.81x | 4.27x | |
| FP-DF, real Ethereum pair | 4 | 1.769x | 1.570x | 1.19x (floor 1.49x) |
| paper CommonSense, Ethereum fifty-day pair | 5 rounds | 7.11x | 5.98x | |
| FP-DF with the repair pass, Ethereum fifty-day pair | 6 | 1.750x | 1.47x (the limit there is 1.190x) | |
| FP-DF, 1000 vs 1000, 100k common | 4 | 2.02x | 1.71x (the limit there is 1.179x) | |

## Checks

- eq. (3) of the paper was evaluated with 150-digit arithmetic for a universe of 2^160; the sparse
  formula agrees to all printed digits.
- The extra term vanishes when the universe has no empty space (every element is in A or B) and is
  within 0.3 % of its limit once there are 50 empty positions per unique element (`ic_and.out`), so a
  hashed key space is firmly in the sparse regime.
- For disjoint small sets the same paper gives (2 / ln 2) k bits for disjointness of sets of size k:
  again one nat per element per side.
