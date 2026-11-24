"""tab_build.py -- collect the chain results (tab_*.jsonl) into mix_table.txt: one design per grid rate
n/d = 101 * 1.2^k (and n/d = 2 as the end point, k = -22), the cheapest one where two chains reached the same rate.
The chain results are read from runs/table next to this file and the table is written next to this file,
wherever it is run from:   python tab_build.py [show]"""
import sys, glob, json, math, io, os
HERE = os.path.dirname(os.path.abspath(__file__))
TABLE_DIR = os.path.join(HERE, 'runs', 'table')
CHAINS = [f for f in sorted(glob.glob(os.path.join(TABLE_DIR, 'tab_*.jsonl')))
          if not os.path.basename(f).startswith(('tab_eval', 'tab_sim'))]
if not CHAINS:      # without them the table would shrink to the one built-in entry
    sys.exit('no chain results (tab_*.jsonl) in %s; mix_table.txt is left as it is' % TABLE_DIR)
P2 = "2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
best = {0: {'chain': 'P2', 'nd': 101.0, 'cost': 1.0089, 'kbar': 9.827, 'delta': 1.204, 'mix': P2}}   # cost: runs/table/tab_p2.out
allr = []
for fn in CHAINS:
    for line in io.open(fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('cost') is None:
            continue
        k = int(round(math.log(r['nd'] / 101.0) / math.log(1.2)))
        r['k'] = k
        r['grid'] = abs(r['nd'] / (101 * 1.2 ** k) - 1) < 1e-4
        if abs(r['nd'] - 2.0) < 1e-6:      # the end point: half of the larger set is different
            k = r['k'] = -22; r['grid'] = True
        allr.append(r)
        if r['grid'] and (k not in best or r['cost'] < best[k]['cost']):
            best[k] = r
if 'show' in sys.argv:
    for r in sorted(allr, key=lambda r: (r['nd'], r['chain'])):
        print('%-3s k=%3d n/d=%9.3f cost %.4f kbar %6.3f delta %.3f %5ds %s %s' % (r['chain'], r['k'], r['nd'], r['cost'], r['kbar'], r['delta'], r.get('secs', 0), '' if r['grid'] else '(anchor)', r['mix']))
with io.open(os.path.join(HERE, 'mix_table.txt'), 'w', encoding='utf-8', newline='\n') as g:
    g.write('# one-way column-weight mixes, one per difference rate n/d = 101 * 1.2^k. Columns: k, n/d, design value' + chr(10))
    g.write('# (cost / limit at unlimited size, density evolution), mix as weight:node fraction. See pick_mix.py.' + chr(10))
    for k in sorted(best):
        r = best[k]
        g.write('%d %.4f %.4f %s' % (k, 2.0 if k == -22 else 101 * 1.2 ** k, r['cost'], r['mix']) + chr(10))
ks = sorted(best)
print('%d grid rates, k = %d..%d, missing: %s' % (len(ks), ks[0], ks[-1], [k for k in range(ks[0], ks[-1] + 1) if k not in best]))
print('design value: worst %.4f, mean %.4f' % (max(best[k]['cost'] for k in ks), sum(best[k]['cost'] for k in ks) / len(ks)))
