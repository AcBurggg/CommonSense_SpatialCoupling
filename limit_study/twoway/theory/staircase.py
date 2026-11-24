# Best possible two-way protocols with a given number of messages, in the sparse limit (huge universe).
#
# Every zero-error protocol costs  eq.(6) + leak,  leak = I(transcript; A | B, A^B) + I(transcript; B | A, A^B):
# what Bob learns about Alice's unique elements beyond "they are not mine", and vice versa (see NOTES.md).
# In the sparse limit a message can do nothing better than "exclude": after Alice's messages so far a fraction e
# of the elements she does NOT hold is still not excluded by her ("alive"); f is the same for Bob.
#   Alice moves e -> e':  Bob finds a fraction (e - e') of his unique elements; Alice learns ln(1/f) nats
#                         about each of those (Bob had not excluded them down to level f).
#   Bob moves f -> f':    the same with the roles swapped.
# leak = b * sum (e - e') ln(1/f)  +  a * sum (f - f') ln(1/e)     [a = Alice's unique elements, b = Bob's]
# The run must end with e = f = e_min: ln(1/e_min) = LAM nats is the strength of the final identification
# (a T-bit check has LAM = T ln 2). With infinitely many infinitesimal steps the leak is  2m + m ln(M/m)  nats,
# m = min(a,b), M = max(a,b), independent of LAM: the buzzer protocol of Braverman-Garg-Pankratov-Weinstein.
# "cell" variant: +1 nat for every unique element at the moment it is exposed, which is what count-per-cell
# sketches cost in addition (the position of an exposed element is a subset choice: log2(e M / a), not log2(M / a)).
import sys, math
import numpy as np

def best(K, a, b, lam, cell=0.0, G=1601):
    """Exact optimum by dynamic programming on a grid of levels. K messages; the first speaker holds `a`
    unique elements, the second `b`. Returns (leak in nats, levels of the first speaker, of the second)."""
    s = np.linspace(0.0, lam, G)            # s = ln(1/level); index 0 is level 1, the last index is e_min
    lev = np.exp(-s)
    c = s + cell * (s > 0)                  # nats learned about an element found while the other side is at level s
    INF = 1e300
    # V[t][i, j]: cost to go, first speaker at level i, second at level j, t = whose turn (0 first, 1 second)
    V = np.full((G, G), INF); V[G - 1, G - 1] = 0.0
    hist = []
    for k in range(K, 0, -1):
        turn = (k - 1) % 2                  # message k is sent by: first speaker if k odd
        if turn == 0:
            # first speaker moves i -> i' >= i: cost b * (lev[i] - lev[i']) * c[j]
            W = V - b * lev[:, None] * c[None, :]
            idx = np.zeros((G, G), dtype=np.int32)
            best_val = W.copy(); arg = np.tile(np.arange(G)[:, None], (1, G))
            for i in range(G - 2, -1, -1):
                better = best_val[i + 1] < best_val[i]
                best_val[i] = np.where(better, best_val[i + 1], best_val[i])
                arg[i] = np.where(better, arg[i + 1], arg[i])
            Vn = best_val + b * lev[:, None] * c[None, :]
        else:
            W = V - a * lev[None, :] * c[:, None]
            best_val = W.copy(); arg = np.tile(np.arange(G)[None, :], (G, 1))
            for j in range(G - 2, -1, -1):
                better = best_val[:, j + 1] < best_val[:, j]
                best_val[:, j] = np.where(better, best_val[:, j + 1], best_val[:, j])
                arg[:, j] = np.where(better, arg[:, j + 1], arg[:, j])
            Vn = best_val + a * lev[None, :] * c[:, None]
        Vn = np.minimum(Vn, INF)
        hist.append((turn, arg))
        V = Vn
    i = j = 0; l1 = []; l2 = []
    for turn, arg in reversed(hist):
        if turn == 0: i = int(arg[i, j]); l1.append(lev[i])
        else: j = int(arg[i, j]); l2.append(lev[j])
    return float(V[0, 0]), (l1, l2)

def lb6(n, a, b):
    f = lambda N, k: (math.lgamma(N + 1) - math.lgamma(k + 1) - math.lgamma(N - k + 1)) / math.log(2)
    return f(n + a, a) + f(n + b, b)

if __name__ == "__main__":
    cases = [("1000 vs 1000, 100k common", 100000, 1000, 1000), ("1000 vs 1000", 1000000, 1000, 1000),
             ("Ethereum shape", 291682708, 340292, 570128)]
    for name, n, a, b in cases:
        LB = lb6(n, a, b)
        m, M = min(a, b), max(a, b)
        inf = (2 * m + m * math.log(M / m)) / math.log(2)
        print("%s: n=%d a=%d b=%d   eq.(6) = %.1f bits;  unlimited messages: %.4f x" % (name, n, a, b, LB, 1 + inf / LB))
        for lam_bits in (16, 24, 40):
            lam = lam_bits * math.log(2)
            print("  final identification %d bits" % lam_bits)
            print("    messages   ideal      per-cell     who speaks first    [first levels in bits: first speaker | second]")
            for K in (2, 3, 4, 5, 6, 8, 12, 24):
                out = []
                for cell in (0.0, 1.0):
                    v1, l1 = best(K, a, b, lam, cell); v2, l2 = best(K, b, a, lam, cell)
                    v, l, who = (v1, l1, 'fewer-unique first') if v1 <= v2 else (v2, l2, 'more-unique first')
                    out.append((v, l, who))
                lv = out[0][1]
                s1 = ",".join("%.1f" % (-math.log2(x)) for x in lv[0][:4]); s2 = ",".join("%.1f" % (-math.log2(x)) for x in lv[1][:4])
                print("    %2d        %.4f x   %.4f x    %-19s [%s | %s]" % (K, 1 + out[0][0] / math.log(2) / LB, 1 + out[1][0] / math.log(2) / LB, out[0][2], s1, s2))
        print()
