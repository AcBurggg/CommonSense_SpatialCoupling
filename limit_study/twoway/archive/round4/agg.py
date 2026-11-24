import json, sys, collections
# python3 agg.py FILE [FILE...] : per tag, means over rows (seeds); KB = first_all + r1 + rest (successful trials)
rows = collections.OrderedDict()
for f in sys.argv[1:]:
    for l in open(f):
        if l.strip():
            r = json.loads(l); rows.setdefault(r['tag'], []).append(r['res'])
LB = {('1000', '1000'): 2.02, ('200', '2000'): 2.03}
for tag, xs in rows.items():
    xs = [x for x in xs if 'error' not in x]
    if not xs: print(tag, 'ERROR'); continue
    n = len(xs)
    kb = [x['avg_first_all_KB'] + x['avg_r1_KB'] + x['avg_rest_KB'] for x in xs]
    m = lambda k: sum(x.get(k, 0) for x in xs) / n
    ok = sum(x['success'] for x in xs); tr = sum(x['trials'] for x in xs); sil = sum(x['silent_errors'] for x in xs)
    lb = xs[0].get('lower_bound_KB', 2.02)
    s = '%-26s seeds %-14s ok %3d/%3d sil %d det %2d | KB %.3f (%s) = %.2fx LB | rnd %.2f | first %.3f r1 %.3f r2 %.3f later %.3f ver %.3f susp %.1f' % (
        tag, '/'.join(str(x['seed']) for x in xs), ok, tr, sil, tr - ok - sil, sum(kb) / n, '/'.join('%.3f' % k for k in kb),
        sum(kb) / n / lb, m('avg_rounds'), m('avg_first_all_KB'), m('avg_r1_KB'), m('avg_r2_KB'),
        m('avg_rest_KB') - m('avg_r2_KB'), m('b_verify_KB'), m('avg_suspects'))
    if 'h_KB' in xs[0]:
        hk = [x['h_KB'] for x in xs]
        s += '\n   HONEST KB %.3f (%s) = %.2fx LB | msgs %.2f | ok %d sil %d aborts %d retried %d | pre %.3f first %.3f r1 %.3f r2 %.3f rest %.3f waste %.3f | d1rms %.3f eff %.2f' % (
            sum(hk) / n, '/'.join('%.3f' % k for k in hk), sum(hk) / n / lb, m('h_msgs'), sum(x['h_success'] for x in xs),
            sum(x['h_silent'] for x in xs), sum(x['h_aborts'] for x in xs), sum(x['h_retried'] for x in xs),
            m('h_pre_KB'), m('h_first_KB'), m('h_r1_KB'), m('h_r2_KB'), m('h_rest_KB'), m('h_wasted_KB'), m('h_d1_rms'), m('h_eff_ratio'))
    print(s)
