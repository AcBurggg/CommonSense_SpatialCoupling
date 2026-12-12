"""mk_cmp_table.py -- writes the chain-comparison table into NOTES_ERASURE.md (between the CMP_TABLE markers)
from the cmp_*_u.jsonl files. Can be run again."""
import io, json

SETS = [
    ('dense, n/d = 2 to 3, 10,000 differences', 'cmp_dense_u.jsonl'),
    ('mid, n/d = 5 to 64, 10,000 differences', 'cmp_mid_u.jsonl'),
    ('sparse, n/d = 101, 10,000 differences', 'cmp_sparse_u.jsonl'),
    ("the paper's points, 100,000 to 2,500,000 differences: only the runs BP alone did not finish", 'cmp_paper_u.jsonl'),
]
COLS = [(0, 'flip search + elimination (the chain before 2026-11-20)'), (1, 'the same + cycle finish'), (2, 'all four steps'),
        (5, 'elimination + erasure finish'), (3, 'erasure finish as in section 2, alone'), (8, 'one step')]
t = ['| set | runs | BP alone | ' + ' | '.join(n for _, n in COLS) + ' |', '|---|---|---|' + '---|' * len(COLS)]
tot = [0, 0] + [0] * len(COLS)
worst = [0.0] * len(COLS)
for name, fn in SETS:
    runs = bp = 0
    ok = [0] * len(COLS)
    try:
        for l in io.open(fn, encoding='utf-8'):
            l = l.strip()
            if not l.startswith('{'):
                continue
            d = json.loads(l)
            runs += d['trials']; bp += d['ok_bp']
            for i, (c, _) in enumerate(COLS):
                ok[i] += d['cmp_ok'][c]
                worst[i] = max(worst[i], d['cmp_secs'][c])
    except IOError:
        pass
    t.append('| %s | %d | %d | ' % (name, runs, bp) + ' | '.join('%d' % x for x in ok) + ' |')
    tot[0] += runs; tot[1] += bp
    for i in range(len(COLS)):
        tot[2 + i] += ok[i]
t.append('| **all** | %d | %d | ' % (tot[0], tot[1]) + ' | '.join('**%d**' % x for x in tot[2:]) + ' |')
t.append('| longest single call, seconds | | | ' + ' | '.join('%.0f' % x for x in worst) + ' |')
table = '\n'.join(t)
fn = '../NOTES_ERASURE.md'
s = io.open(fn, encoding='utf-8').read()
B, E = '<!-- CMP_TABLE_BEGIN -->', '<!-- CMP_TABLE_END -->'
if B in s:
    a, b = s.index(B), s.index(E)
    s = s[:a] + B + '\n' + table + '\n' + s[b:]
    io.open(fn, 'w', encoding='utf-8', newline='\n').write(s)
print(table)
