"""tab_eval.py -- how much the table loses off its grid (design values, density evolution).

For every pair of neighbouring table rates (lo = denser, hi = sparser):
  next   : the mix of hi used at the rate of lo: the worst case of the rule "take the next sparser entry"
  interp : the interpolated mix in the middle of the step (geometric mean of the two rates)
A full threshold search costs minutes per point, so each point is only tested at fixed margins above the
reference (the table's design value at lo for 'next', the mean of the two design values for 'interp'):
+0.3 %, +0.6 %, +1.2 %, +2.5 %, +5 % of the limit; the first margin that decodes is recorded (loss_le).

  python tab_eval.py part=<i> of=<n> [kmin=..] [kmax=..]     appends to tab_eval_<i>.jsonl
A (rate, mix) pair already present in a tab_eval_*.jsonl is skipped, so the script can be rerun after the
table has changed.
"""
import sys, math, json, io, glob
from de_lp import de_run, node_to_edge
import pick_mix
from mk_table import LB

MARGINS = (0.003, 0.006, 0.012, 0.025, 0.05)
kv = dict(a.split('=', 1) for a in sys.argv[1:] if '=' in a)
part, of = int(kv.get('part', 0)), int(kv.get('of', 1))
kmin, kmax = int(kv.get('kmin', -99)), int(kv.get('kmax', 99))     # only steps whose two ends lie in kmin..kmax
have = set()
for fn in glob.glob('tab_eval_*.jsonl'):
    for l in io.open(fn, encoding='utf-8'):
        d = json.loads(l)
        if 'loss_le' in d:
            have.add((round(d['nd'], 4), d['mix']))
T = pick_mix.table()
jobs = []
for j in range(1, len(T)):
    lo, hi = T[j - 1], T[j]
    if hi[2] - lo[2] != 1 or lo[2] < kmin or hi[2] > kmax:
        continue
    jobs.append((j, 'next', 0.0, lo[0], hi[1], lo[3]))
    mid = math.sqrt(lo[0] * hi[0])
    jobs.append((j, 'interp', 0.5, mid, pick_mix.pick(mid, 'interp'), 0.5 * (lo[3] + hi[3])))
for n, (j, rule, t, nd, mix, ref) in enumerate(jobs):
    if n % of != part or (round(nd, 4), mix) in have:
        continue
    lb = LB(nd)
    lam, kb = node_to_edge(pick_mix.parse(mix))
    loss = None
    for mg in MARGINS:
        if de_run(lam, kb * nd / (lb * (ref + mg)), 1.0 / nd, iters=4000)[0]:
            loss = mg; break
    rec = {'k_hi': T[j][2], 'nd_lo': T[j - 1][0], 'nd_hi': T[j][0], 'rule': rule, 't': t, 'nd': round(nd, 4),
           'ref': round(ref, 5), 'loss_le': loss, 'mix': mix}
    with io.open('tab_eval_%d.jsonl' % part, 'a', encoding='utf-8') as g:
        g.write(json.dumps(rec) + chr(10))
print('EVAL_DONE', part)
