# DE thresholds of given mixes at difference rates they were not designed for, and of mixes interpolated
# (in ln(n/d)) between two designs.   python thr_grid.py
import math, sys
import de_lp
from de_lp import parse_mix, threshold, fmt
def LB(nd): return (math.lgamma(nd * 1e6 + 1) - math.lgamma(1e6 + 1) - math.lgamma(nd * 1e6 - 1e6 + 1)) / math.log(2) / 1e6
N13 = "2:0.3642,3:0.3212,5:0.0023,6:0.0085,7:0.1606,8:0.0381,20:0.0705,30:0.0011,40:0.0099,70:0.0163,100:0.0072"
N21 = "2:0.3215,3:0.3380,7:0.1753,8:0.0508,20:0.0763,30:0.0012,40:0.0126,70:0.0168,100:0.0072"
P2 = "2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
N1001 = "2:0.0896,3:0.3069,6:0.1609,7:0.1898,16:0.1360,20:0.0217,30:0.0092,40:0.0329,50:0.0241,70:0.0021,100:0.0131,150:0.0137"
def interp(m1, nd1, m2, nd2, nd):
    t = (math.log(nd) - math.log(nd1)) / (math.log(nd2) - math.log(nd1))
    a, b = parse_mix(m1), parse_mix(m2)
    return {k: (1 - t) * a.get(k, 0.0) + t * b.get(k, 0.0) for k in sorted(set(a) | set(b))}
def thr(f, nd):
    lb = LB(nd)
    r = threshold(f, nd, lo=lb * 1.001, hi=lb * 1.6, tol=0.004)
    return r, (r / lb if r else float('nan'))
jobs = []
for nd in (51, 71, 101, 141, 201): jobs.append(("P2 (design 101)", parse_mix(P2), nd))
for nd in (21, 33, 51): jobs.append(("N21 (design 21)", parse_mix(N21), nd))
for nd in (33, 46, 51, 71): jobs.append(("interp 21..101", interp(N21, 21, P2, 101, nd), nd))
for nd in (201, 318, 500): jobs.append(("interp 101..1001", interp(P2, 101, N1001, 1001, nd), nd))
for name, f, nd in jobs:
    r, x = thr(f, nd)
    print("%-18s n/d=%-5d threshold %.4f x   (r=%s)   %s" % (name, nd, x, r, fmt(f) if name.startswith('interp') else ''), flush=True)
