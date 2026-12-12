"""cmp_summ.py -- chain comparison: exact runs per chain of finishing steps, per batch and in total.
   python cmp_summ.py <files> [by=nd]   (by=nd: totals per n/d instead of one line per batch)"""
import json, io, sys
NAMES = ['flip+ge', 'flip+cyc+ge', 'all four', 'erasure', 'flip+erasure', 'ge+erasure', 'flip+ge+erasure', 'ge', 'one step']
files = [a for a in sys.argv[1:] if '=' not in a]
bynd = 'by=nd' in sys.argv
rows = {}
order = []
for fn in files:
    for l in io.open(fn, encoding='utf-8'):
        l = l.strip()
        if not l.startswith('{'):
            continue
        d = json.loads(l)
        if 'cmp_ok' not in d:
            continue
        key = ('%.3f' % (d['n'] / d['d']),) if bynd else (fn, d['n'], d['d'], '%.4f' % d['base_over_lb'])
        if key not in rows:
            rows[key] = [0, 0, [0] * len(NAMES), [0.0] * len(NAMES), d['n'], d['d']]
            order.append(key)
        r = rows[key]
        r[0] += d['trials']; r[1] += d['ok_bp']
        for c in range(min(len(NAMES), len(d['cmp_ok']))):
            r[2][c] += d['cmp_ok'][c]
            r[3][c] = max(r[3][c], d['cmp_secs'][c])
print('%-34s %5s %5s | ' % ('batch', 'runs', 'BP') + ' '.join('%12s' % x[:12] for x in NAMES))
tot = [0, 0, [0] * len(NAMES), [0.0] * len(NAMES)]
for key in order:
    r = rows[key]
    name = ('n/d=%s' % key[0]) if bynd else 'n=%d ones=%d x=%s' % (key[1], key[2], key[3])
    print('%-34s %5d %5d | ' % (name, r[0], r[1]) + ' '.join('%12d' % x for x in r[2]))
    tot[0] += r[0]; tot[1] += r[1]
    for c in range(len(NAMES)):
        tot[2][c] += r[2][c]; tot[3][c] = max(tot[3][c], r[3][c])
print('%-34s %5d %5d | ' % ('TOTAL', tot[0], tot[1]) + ' '.join('%12d' % x for x in tot[2]))
print('%-34s %5s %5s | ' % ('longest single call, s', '', '') + ' '.join('%12.1f' % x for x in tot[3]))
