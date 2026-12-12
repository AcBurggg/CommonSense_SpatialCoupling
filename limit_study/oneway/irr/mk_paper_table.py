"""mk_paper_table.py -- writes the table of the paper's dense one-way points into NOTES_ERASURE.md
(between the PAPER_TABLE markers) from ef_paper.jsonl and kd_big.jsonl. Can be run again."""
import io, json

ROWS = [  # differences, n, ones, limit KB, before today
    (500000, 1500000, 500000, '172.2', '1.045x: 4 of 4; 1.03x: 3 of 4'),
    (1000000, 2000000, 1000000, '250.0', '1.03x: 4 of 4'),
    (1500000, 2500000, 1000000, '303.4', '1.03x: 4 of 4'),
    (2000000, 3000000, 1000000, '344.4', '1.03x: 4 of 4'),
    (2500000, 3500000, 1000000, '377.6', '1.03x: 4 of 4'),
]


def lines(fn):
    out = []
    try:
        for l in io.open(fn, encoding='utf-8'):
            l = l.strip()
            if l.startswith('{'):
                out.append(json.loads(l))
    except IOError:
        pass
    return out


bp = lines('ef_paper.jsonl')
nobp = lines('kd_big.jsonl')
t = ['| differences | limit | before (BP and the earlier steps) | BP, all steps and the erasure finish | no BP |', '|---|---|---|---|---|']
for diff, n, ones, lim, before in ROWS:
    cells = []
    for d in sorted([x for x in bp if x['n'] == n and x['d'] == ones], key=lambda x: -x['base_over_lb']):
        how = []
        for key, name in (('fin_ok', 'flip search'), ('cyc_ok', 'cycle'), ('ge_ok', 'elimination'), ('ef_ok', 'erasure')):
            if d.get(key, 0):
                how.append('%d by the %s step' % (d[key], name) if name != 'flip search' else '%d by the flip search' % d[key])
        cells.append('%.3fx: %d of %d%s' % (d['base_over_lb'], d['ok'], d['trials'], (' (' + ', '.join(how) + ')') if how else ''))
    agg = {}
    for d in nobp:
        if d['n'] == n and d['d'] == ones:
            k = '%.3f' % d['base_over_lb']
            a = agg.setdefault(k, [0, 0])
            a[0] += d['ok']; a[1] += d['trials']
    nb = '; '.join('%sx: %d of %d' % (k, agg[k][0], agg[k][1]) for k in sorted(agg, reverse=True)) or 'does not apply (fewer rows than unknowns)'
    t.append('| %s | %s KB | %s | %s | %s |' % (format(diff, ','), lim, before, '; '.join(cells) or 'not run', nb))
table = '\n'.join(t)
fn = '../NOTES_ERASURE.md'
s = io.open(fn, encoding='utf-8').read()
B, E = '<!-- PAPER_TABLE_BEGIN -->', '<!-- PAPER_TABLE_END -->'
if '@@PAPER_TABLE@@' in s:
    s = s.replace('@@PAPER_TABLE@@', B + '\n' + table + '\n' + E)
else:
    a, b = s.index(B), s.index(E)
    s = s[:a] + B + '\n' + table + '\n' + s[b:]
io.open(fn, 'w', encoding='utf-8', newline='\n').write(s)
print(table)
