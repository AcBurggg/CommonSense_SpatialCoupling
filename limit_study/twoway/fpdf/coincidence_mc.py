# Monte Carlo of the fingerprint coincidences that FP-DF (v3) cannot settle and has to flag.
# Nothing is decoded here. The script draws which unique elements share a fingerprint and applies the
# protocol's bucket logic to every such value.
#   python coincidence_mc.py [runs]
# n common elements, a = |A minus B|, b = |B minus A|, M = c * (n + a) fingerprint values.
# Per fingerprint value: XA / XB unique elements of Alice / Bob, C common elements.
import sys, math
import numpy as np

runs = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
rng = np.random.default_rng(12345)


def ft_for(lam, tail=1e-4):
    t = 0
    term = math.exp(-lam)
    cdf = term
    while 1 - cdf > tail:
        t += 1
        term *= lam / t
        cdf += term
    return max(1, t)


def one_run(n, a, b, M, ft):
    pa = rng.integers(0, M, size=a)
    pb = rng.integers(0, M, size=b)
    vals, inv = np.unique(np.concatenate([pa, pb]), return_inverse=True)
    xa = np.bincount(inv[:a], minlength=len(vals))
    xb = np.bincount(inv[a:], minlength=len(vals))
    multi = np.nonzero(xa + xb >= 2)[0]
    out = dict(m1=0, m2=0, amb=0, hid=0, nmis=0)
    # hidden pairs etc. among the multi buckets; single buckets never fail and never mismatch
    cs = rng.poisson(n / M, size=len(multi))
    for XA, XB, C in zip(xa[multi], xb[multi], cs):
        XA, XB, C = int(XA), int(XB), int(C)
        o, ca = C + XB, C + XA
        dm = (o - ca) & 3
        d = 1 if dm == 1 else -1 if dm == 3 else (2 if o >= 2 else -2) if dm == 2 else 0
        if d > 0 and o < d:
            d = 0
        if o == 0 and XA == 3:
            out['m1'] += 1          # only the second Gray bit flips at an empty value: not a variable
            continue
        mismatch = False
        if d > 0:
            if o == d:
                mismatch = not (C == 0 and XA == 0)          # he dropped o elements; right only if all are his
            else:
                if XB != d:
                    out['amb'] += 1                            # replies do not give the announced count
                    continue
                mismatch = XA > 0
        elif d < 0:
            if ca == 0:
                out['hid'] += 1                                # he names a value she does not occupy
                continue
            if ca == 1:
                mismatch = not (XA == 1)
                if XB > 0:
                    mismatch = True
            elif o == 0:
                mismatch = False
            elif o >= ca or XB > 0:
                out['m2'] += 1                                 # tie syndrome has no solution / counts inconsistent
                continue
            else:
                mismatch = False
        else:
            mismatch = (XA > 0 or XB > 0)
            if mismatch and ca == 0:
                out['hid'] += 1
                continue
        out['nmis'] += mismatch
    if out['nmis'] > ft:
        out['hid'] += 1
    return out


for (n, a, b, c) in [(1000000, 10000, 10000, 8), (100000, 1000, 1000, 8), (100000, 1000, 1000, 6), (100000, 1000, 1000, 4), (100000, 200, 2000, 48)]:
    M = int(c * (n + a))
    ft = ft_for(a * b / M)
    R = runs if n < 500000 else max(2000, runs // 4)
    tot = dict(m1=0, m2=0, amb=0, hid=0)
    anyfail = 0
    mis = 0
    for _ in range(R):
        o = one_run(n, a, b, M, ft)
        f = 0
        for k in tot:
            tot[k] += (o[k] > 0)
            f |= (o[k] > 0)
        anyfail += f
        mis += o['nmis']
    print('n=%d a=%d b=%d c=%g  finder t=%d  runs=%d | flagged: message 1 %.4f  message 2 %.4f  ambiguous %.4f  finder %.4f | any %.4f | mismatched fingerprints per run %.2f' % (
        n, a, b, c, ft, R, tot['m1'] / R, tot['m2'] / R, tot['amb'] / R, tot['hid'] / R, anyfail / R, mis / R))
    sys.stdout.flush()
