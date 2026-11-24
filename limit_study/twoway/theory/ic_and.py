# True limit of two-way SetX from the exact information complexity of AND
# (Braverman, Garg, Pankratov, Weinstein, "From Information to Exact Communication", ECCC TR12-171 / STOC 2013).
# Set intersection over a universe U is |U| independent copies of AND(x_i, y_i); the amortized zero-error
# communication equals the internal information complexity IC_mu(AND, 0), eq. (3)-(5) of that paper.
#   mu = [[alpha, beta], [gamma, delta]] with alpha = P(0,0), beta = P(x=0,y=1), gamma = P(x=1,y=0), delta = P(1,1).
# Here x_i = [i in A], y_i = [i in B]:  delta = n/U (common), gamma = a/U (only Alice), beta = b/U (only Bob).
import sys
from decimal import Decimal, getcontext
from math import lgamma
import math
getcontext().prec = 150
def mpf(x): return x if isinstance(x, Decimal) else Decimal(x)
def log(x): return mpf(x).ln()
ln2 = log(2)
def lg(x): return log(x) / ln2
def H(p):
    p = mpf(p)
    if p <= 0 or p >= 1: return mpf(0)
    return -p * lg(p) - (1 - p) * lg(1 - p)

def ic_sym(alpha, beta):
    """eq. (3): symmetric prior, beta = P(0,1) = P(1,0), delta = 1 - alpha - 2 beta."""
    alpha, beta = mpf(alpha), mpf(beta)
    delta = 1 - alpha - 2 * beta
    t = beta / ln2 + 2 * delta * lg((delta + beta) / delta) + 2 * beta * lg((delta + beta) / beta)
    if alpha > 0:
        t += beta * beta / alpha * lg(beta / (beta + alpha)) + alpha * lg((alpha + beta) / alpha)
    else:
        t += -beta / ln2
    return t

def ic(alpha, beta, gamma):
    """eq. (4),(5): general prior. If beta < gamma Bob speaks first; if beta > gamma, by symmetry, Alice."""
    alpha, beta, gamma = mpf(alpha), mpf(beta), mpf(gamma)
    if beta == gamma: return ic_sym(alpha, beta)
    if beta > gamma: return ic(alpha, gamma, beta)      # transpose
    delta = 1 - alpha - beta - gamma
    r = beta / gamma
    first = (alpha + beta) * H(beta / (alpha + beta) + r * alpha / (alpha + beta)) \
          + (gamma + delta) * H(delta / (gamma + delta) + r * gamma / (gamma + delta)) \
          - (alpha + gamma) * H(r)
    t = 1 - alpha - gamma + beta + alpha * beta / gamma
    return first + t * ic_sym(beta * alpha / gamma / t, beta / t)

def lb6(n, a, b):
    """eq. (6) of the CommonSense paper: log2 C(|A|, a) + log2 C(|B|, b)."""
    f = lambda N, k: (lgamma(N + 1) - lgamma(k + 1) - lgamma(N - k + 1)) / math.log(2)
    return mpf(f(n + a, a) + f(n + b, b))

def lb_iid(n, a, b, U):
    """H(f|X) + H(f|Y) for the i.i.d. model (the same quantity up to O(log) terms)."""
    return (n + a) * H(mpf(a) / (n + a)) + (n + b) * H(mpf(b) / (n + b))

def report(name, n, a, b, U=mpf(2) ** 160):
    n, a, b = int(n), int(a), int(b)
    alpha = 1 - (mpf(n) + a + b) / U
    tot = U * ic(alpha, mpf(b) / U, mpf(a) / U)
    lb = lb6(n, a, b); li = lb_iid(n, a, b, U)
    lo, hi = min(a, b), max(a, b)
    sparse = (2 * lo + lo * log(mpf(hi) / mpf(lo))) / ln2
    print("%-28s n=%d a=%d b=%d" % (name, n, a, b))
    print("   eq.(6) bound          %14.1f bits  = %.4f KB" % (lb, lb / 8000))
    print("   H(f|X)+H(f|Y), iid    %14.1f bits" % li)
    print("   IC(AND) * |U|         %14.1f bits  = %.4f KB   = %.4f x eq.(6)   (excess %.1f bits)" % (tot, tot / 8000, tot / lb, tot - li))
    print("   sparse-limit formula  excess = (2 m + m ln(M/m)) / ln 2 = %.1f bits  (m = min, M = max of a, b);  %.3f bits per unique element" % (sparse, sparse / (a + b)))

if __name__ == "__main__":
    report("1000 vs 1000 (n=1e5)", 100000, 1000, 1000)      # the instance of the two-way tables of the report
    report("1000 vs 1000 (n=1e6)", 1000000, 1000, 1000)
    report("10000 vs 10000 (n=1e6)", 1000000, 10000, 10000)
    report("Ethereum 1/100 shape", 2916526, 3403, 5701)
    report("Ethereum one-day pair", 291682708, 340292, 570128)
    report("Ethereum fifty-day pair", 275336923, 5636348, 16885834)
    report("paper Table: 1e6, 1e4 one-sided", 1000000, 0, 10000) if False else None
    # dependence on the size of the universe (how much "empty space" there is)
    print()
    n, a, b = 1000000, 1000, 1000
    for mult in (1.0001, 1.001, 1.002, 1.004, 1.01, 1.1, 2, 16, 2.0 ** 20, 2.0 ** 140):
        U = mpf(n + a + b) * mpf(mult); lu = '%.4g' % (math.log2(n + a + b) + math.log2(mult))
        alpha = 1 - (mpf(n) + a + b) / U
        tot = U * ic(alpha, mpf(b) / U, mpf(a) / U)
        print("   |U| = 2^%-8s  empty/unique = %12.3g   IC/eq.(6) = %.4f" % (lu, float((U - n - a - b) / (a + b)), tot / lb6(n, a, b)))
