"""tpass.py -- second design pass with denser rows: for each given grid index k the table's current mix is made
heavier (average weight * grow, mass added at weight heavy) and redesigned at the same rate; tab_build.py then
keeps the cheaper of the two.   python tpass.py tag=T grow=1.12 heavy=70 ks=-19,-18,...
"""
import sys, subprocess, io, os
import pick_mix
MK_TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mk_table.py')   # found from where this file is
kv = dict(a.split('=', 1) for a in sys.argv[1:] if '=' in a)
tag, grow, heavy = kv.get('tag', 'T'), float(kv.get('grow', 1.12)), int(kv.get('heavy', 70))
ks = [int(x) for x in kv['ks'].split(',')]
T = {r[2]: r for r in pick_mix.table()}
ps = []
for k in ks:
    if k not in T:
        print('k=%d not in the table yet' % k); continue
    nd, mix = T[k][0], T[k][1]
    f = pick_mix.parse(mix)
    kb = sum(i * v for i, v in f.items())
    eps = (grow - 1.0) * kb / (heavy - kb)
    name = '%s%d' % (tag, k)
    cmd = 'python "%s" name=%s nds=%.6f seed="%s" thick=%d:%.5f' % (MK_TABLE, name,101 * 1.2 ** k if nd > 2.01 else 2.0, mix, heavy, eps)
    ps.append(subprocess.Popen(cmd, shell=True, stdout=io.open('tab_%s.err' % name, 'a'), stderr=subprocess.STDOUT))
for p in ps:
    p.wait()
print('TPASS_DONE', tag, ks)
