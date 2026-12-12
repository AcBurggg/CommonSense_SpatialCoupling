"""tab_eval_summ.py -- table of the off-grid losses written by tab_eval.py (design values)"""
import glob, io, json, sys
import pick_mix

T = {r[2]: r for r in pick_mix.table()}
R = {}
for fn in glob.glob('tab_eval_*.jsonl'):
    for l in io.open(fn, encoding='utf-8'):
        d = json.loads(l)
        if 'ref' not in d:
            continue
        # keep only results for the mixes that are in the table now
        k = d['k_hi']
        if k not in T or k - 1 not in T:
            continue
        want = T[k][1] if d['rule'] == 'next' else pick_mix.pick((T[k - 1][0] * T[k][0]) ** 0.5, 'interp')
        if d['mix'] == want:
            R[(k, d['rule'])] = d
f = lambda d: '  ?   ' if d is None else ('> 5 %' if d['loss_le'] is None else '<=%.1f%%' % (100 * d['loss_le']))
short = 'short' in sys.argv
print('step (n/d)              design lo / hi     next entry at lo    interpolated at the middle')
cnt = {'next': {}, 'interp': {}}
for k in sorted(T):
    if k - 1 not in T:
        continue
    a, b = R.get((k, 'next')), R.get((k, 'interp'))
    if not short or a is None or b is None or a['loss_le'] != 0.025 or b['loss_le'] != 0.003:
        print('%9.3f .. %9.3f   %.4f / %.4f        %s              %s' % (T[k - 1][0], T[k][0], T[k - 1][3], T[k][3], f(a), f(b)))
    for rule, d in (('next', a), ('interp', b)):
        if d is not None:
            key = d['loss_le']
            cnt[rule][key] = cnt[rule].get(key, 0) + 1
for rule in ('next', 'interp'):
    tot = sum(cnt[rule].values())
    print('%-6s: %d steps evaluated; ' % (rule, tot) + ', '.join(
        '%s: %d' % ('more than 5 %' if key is None else 'within %.1f %%' % (100 * key), cnt[rule][key])
        for key in sorted(cnt[rule], key=lambda x: 9 if x is None else x)))
