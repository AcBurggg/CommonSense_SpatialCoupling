"""tloop.py -- repeat the "denser rows" redesign of one table rate until it stops paying.

  python tloop.py k=-17 [grow=1.12] [heavy=70] [rounds=4] [mingain=0.0008]

Each round takes the best mix found so far for grid index k (mix_table.txt at the start), raises its average
column weight by the factor grow (mass added at weight heavy), finds where that decodes and lets the LP of
mk_table.py improve it at the same rate. Every round is appended to tab_L<k>.jsonl (tab_build.py keeps the
cheapest design per rate); the loop ends when a round gains less than mingain in cost / limit.
"""
import sys, io, json, time
import pick_mix
from de_lp import parse_mix, threshold, fmt
from mk_table import LB, design

kv = dict(a.split('=', 1) for a in sys.argv[1:] if '=' in a)
k = int(kv['k'])
grow, heavy = float(kv.get('grow', 1.12)), int(kv.get('heavy', 70))
rounds, mingain = int(kv.get('rounds', 4)), float(kv.get('mingain', 0.0008))
row = [r for r in pick_mix.table() if r[2] == k][0]
nd, best_mix, best_cost = row[0], row[1], row[3]
if abs(nd / (101 * 1.2 ** k) - 1) < 1e-3:
    nd = 101 * 1.2 ** k
name = 'L%d' % k
lf = io.open('tab_%s.log' % name, 'a', encoding='utf-8')


def log(s):
    lf.write(s + chr(10)); lf.flush()


lb = LB(nd)
log('nd %.4f k=%d start cost %.4f %s' % (nd, k, best_cost, best_mix))
for rnd in range(rounds):
    t0 = time.time()
    f = parse_mix(best_mix)
    kb = sum(i * v for i, v in f.items())
    eps = (grow - 1.0) * kb / (heavy - kb)
    f = {i: v * (1 - eps) for i, v in f.items()}
    f[heavy] = f.get(heavy, 0.0) + eps
    r = threshold(f, nd, lo=lb * 1.001, hi=lb * 1.25, tol=0.004 * lb)
    if r is None:
        log('round %d: the heavier mix does not decode below 1.25 x, stop' % rnd); break
    r *= 1.003
    kb = sum(i * v for i, v in f.items())
    log('round %d: start r=%.4f (%.4f x) kbar %.3f delta %.3f %s' % (rnd, r, r / lb, kb, kb / r, fmt(f)))
    r1, f1 = design(f, r, nd, log)
    fr = parse_mix(fmt(f1))
    rt = threshold(fr, nd, lo=r1 * 0.998, hi=r1 * 1.004, tol=0.0006 * r1)
    if rt is None:
        rt = threshold(fr, nd, lo=r1 * 1.004, hi=r1 * 1.03, tol=0.0006 * r1)
    if rt is None:
        log('round %d: rounded mix does not decode, stop' % rnd); break
    kb = sum(i * v for i, v in fr.items())
    cost = rt / lb
    rec = {'chain': name, 'nd': nd, 'LB': round(lb, 5), 'r_lp': round(r1, 5), 'r': round(rt, 5), 'cost': round(cost, 5),
           'kbar': round(kb, 4), 'delta': round(kb / rt, 4), 'mix': fmt(fr), 'secs': round(time.time() - t0)}
    with io.open('tab_%s.jsonl' % name, 'a', encoding='utf-8') as g:
        g.write(json.dumps(rec) + chr(10))
    log('nd %.3f DONE r=%.4f cost %.4f kbar %.3f delta %.3f %s  (%.0fs)' % (nd, rt, cost, kb, kb / rt, fmt(fr), time.time() - t0))
    if cost < best_cost - mingain:
        best_cost, best_mix = cost, fmt(fr)
    else:
        log('round %d gained less than %.4f, stop' % (rnd, mingain)); break
log('CHAIN_DONE')
