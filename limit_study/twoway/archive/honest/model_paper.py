# Planning aid for paper scale: assumes the n=100k oracle cost curve scales linearly with d (x10).
import json, math
import numpy as np
cur = {}
for l in open('curve.jsonl'):
    x = json.loads(l)['res']; case = 'sym' if x['dA'] == x['dB'] else 'asy'
    cur.setdefault(case, {})[round(x['ratio'], 3)] = (10 * (x['h_KB'] - x['h_pre_KB']), 10 * x['h_first_KB'])
pse = {}
for l in open('estonly.jsonl'):
    r = json.loads(l); x = r['res']
    if r['case'].startswith('n=1000000'): pse[r['m']] = (x['h_pre_KB'] - 0.008, x['h_d1_rms'])
pse[2048] = (pse[1024][0] * 2, pse[1024][1] / math.sqrt(2)); pse[4096] = (pse[1024][0] * 4, pse[1024][1] / 2)
for case, r0, rmin in (('sym', 6.0, 5.5), ('asy', 5.5, 4.5)):
    rs = sorted(cur[case]); C = np.array([cur[case][r][0] for r in rs]); F = np.array([cur[case][r][1] for r in rs])
    z = np.linspace(-4, 4, 801); w = np.exp(-z * z / 2); w /= w.sum()
    print(case, 'oracle %.2f' % np.interp(r0, rs, C))
    for m in sorted(pse):
        pc, sg = pse[m]; res = []
        for g in np.arange(0.95, 1.35, 0.0125):
            tot = 0
            for zi, wi in zip(z, w):
                rho = r0 * g * math.exp(sg * zi)
                if rho < rmin: cost = float(np.interp(rho, rs, F, left=F[0])) + np.interp(r0, rs, C)
                else: cost = float(np.interp(rho, rs, C)) + max(0, rho - rs[-1]) * 3.5
                tot += wi * cost
            res.append((tot + pc, g))
        res.sort(); print('  m=%d sigma=%.3f pse=%.2f KB -> E=%.2f KB at margin %.3f' % (m, sg, pc, res[0][0], res[0][1]))
