# DE thresholds of the wide-margin designs (stab=0.7 and 0.5 at n/d = 101) across difference rates
import math
from de_lp import parse_mix, threshold
def LB(nd): return (math.lgamma(nd * 1e6 + 1) - math.lgamma(1e6 + 1) - math.lgamma(nd * 1e6 - 1e6 + 1)) / math.log(2) / 1e6
M = {"R70": "2:0.1444,3:0.4368,7:0.1334,8:0.0981,12:0.0628,16:0.0032,20:0.0438,30:0.0262,40:0.0092,50:0.0223,100:0.0102,150:0.0097",
     "R50": "2:0.1040,3:0.4899,7:0.1049,8:0.1002,12:0.0826,16:0.0019,20:0.0381,30:0.0252,40:0.0121,50:0.0216,100:0.0106,150:0.0090"}
for name in ("R70", "R50"):
    f = parse_mix(M[name])
    for nd in (36, 51, 71, 101, 141, 201, 283, 400):
        lb = LB(nd)
        r = threshold(f, nd, lo=lb * 1.001, hi=lb * 1.6, tol=0.004)
        print("%s n/d=%-4d threshold %s" % (name, nd, ("%.4f x" % (r / lb)) if r else "does not decode"), flush=True)
