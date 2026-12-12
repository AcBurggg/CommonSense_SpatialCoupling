# Expected honest cost model (planning aid only; tuning decisions are then checked by runs on seed 1).
# Oracle cost curve C(rho) and first-message cost F(rho) measured on seed 1 (curve.jsonl), PSE cost and
# rms error per bins m (estonly.jsonl), d1/d ~ lognormal(0, sigma). Bob aborts if rho < a (exact: dhat2
# is ~0.5% accurate), wasting F(rho), then retries at ratio r0 (cost C(r0) without the pre-message).
import json, math, sys
import numpy as np
cur = {}
for l in open('curve.jsonl'):
    r = json.loads(l); x = r['res']
    case = 'sym' if x['dA'] == x['dB'] else 'asy'
    cur.setdefault(case, {})[round(x['ratio'], 3)] = (x['h_KB'] - x['h_pre_KB'], x['h_first_KB'])
pse = {}
for l in open('estonly.jsonl'):
    r = json.loads(l); x = r['res']
    pse[(r['case'], r['m'])] = (x['h_pre_KB'] - 0.008, x['h_d1_rms'])
cases = {'sym': ('n=100000 dA=1000 dB=1000', 6.0, 5.5), 'asy': ('n=100000 dA=200 dB=2000', 5.5, 4.5)}
for case, (cs, r0, rmin) in cases.items():
    rs = sorted(cur[case]); C = np.array([cur[case][r][0] for r in rs]); F = np.array([cur[case][r][1] for r in rs])
    def c_of(rho):
        if rho < rs[0]: return None
        return float(np.interp(rho, rs, C))
    def f_of(rho): return float(np.interp(rho, rs, F, left=F[0] - 0.27 * (rs[0] - rho)))
    best = []
    for m in (64, 128, 256, 512):
        pc, sg = pse[(cs, m)]
        z = np.linspace(-4, 4, 801); w = np.exp(-z * z / 2); w /= w.sum()
        for g in np.arange(0.95, 1.35, 0.025):
            for a in (rmin, rmin + 0.25, rmin + 0.5):
                tot = 0
                for zi, wi in zip(z, w):
                    rho = r0 * g * math.exp(sg * zi)
                    if rho < a or c_of(rho) is None: cost = f_of(rho) + c_of(r0)
                    else: cost = c_of(min(rho, rs[-1])) + max(0, rho - rs[-1]) * 0.35
                    tot += wi * cost
                best.append((tot + pc + 0.008, m, round(g, 3), a))
    best.sort()
    print(case, 'oracle C(r0)=%.3f' % c_of(r0))
    for b in best[:8]: print('  E[KB]=%.3f m=%d margin=%.3f abort=%.2f' % b)
    for m in (64, 128, 256, 512): print('  best for m=%d:' % m, [b for b in best if b[1] == m][0])
