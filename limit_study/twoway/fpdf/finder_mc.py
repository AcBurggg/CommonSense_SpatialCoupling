# Monte-Carlo of the mismatch finder alone: k hidden pairs among N candidate fingerprints, l3 rows,
# 32 planes x 3 rows per fingerprint. Compares the old rule (>= 8 planes with all 3 rows set) with the
# likelihood-ratio rule (rho = measured density of the sketch, threshold ln(N/eps)).
import numpy as np, sys, math
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
N, FPL, EPS = 97000, 32, 0.01
NS = 20000   # random candidates sampled per trial for the false-alarm estimate
def trial(k, l3):
    rows = rng.integers(0, l3, size=(k, FPL, 3))
    bits = rng.integers(0, 2, size=(k, FPL)).astype(bool)
    syn = np.zeros(l3, dtype=np.int8)
    np.add.at(syn, rows[bits].ravel(), 1)
    syn &= 1
    rho = min(0.49, max(1.0 / l3, syn.mean()))
    lr = math.log((1 - rho) / rho)
    def score(rr):                       # rr: (m, FPL, 3) row indices
        s = syn[rr].sum(axis=2)          # set rows per plane
        llr = np.logaddexp(np.log(0.5) + (2 * s - 3) * lr, np.log(0.5))
        return llr.sum(axis=1), (s == 3).sum(axis=1)
    thr = math.log(N / EPS)
    st, pt = score(rows)
    sr, pr = score(rng.integers(0, l3, size=(NS, FPL, 3)))
    return (st >= thr).all(), (sr >= thr).mean() * N, (pt >= 8).all(), (pr >= 8).mean() * N
T = int(sys.argv[2]) if len(sys.argv) > 2 else 300
print("l3    k   LLR: P(all found)  false alarms/run | old rule: P(all found)  false alarms/run")
for l3 in (192, 256, 384, 512, 711):
    for k in (1, 2, 3, 4, 5, 6, 8):
        r = np.array([trial(k, l3) for _ in range(T)], dtype=float)
        print("%4d %3d        %.3f          %7.3f       |        %.3f          %7.3f" % (l3, k, r[:, 0].mean(), r[:, 1].mean(), r[:, 2].mean(), r[:, 3].mean()))
