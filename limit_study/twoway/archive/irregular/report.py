import json, collections, sys, os
# Tables for NOTES.md: seed-1 design x ratio grid (results.jsonl), final seeds (final.jsonl) incl. the
# field-for-field check of round3's commands against round3/final.jsonl, and stress (stress.jsonl).
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
def rows(f):
    p = os.path.join(D, f)
    return [json.loads(l) for l in open(p) if l.strip()] if os.path.exists(p) else []
def tot(x): return x['avg_first_all_KB'] + x['avg_r1_KB'] + x['avg_rest_KB']
def design(r):
    x = r['res']
    if x.get('rs_a', 0): return 'rowsplit f=%.2f a=%d' % (x['rs_f'], x['rs_a'])
    return x.get('kdist') or 'regular k=%d' % x['k']
def case(x): return 'sym' if x['dA'] == x['dB'] else 'asym'

print('## seed-1 grid (8 trials; default bt knobs unless the tag says otherwise)')
G = collections.defaultdict(list)
for r in rows('results.jsonl'):
    x = r['res']
    if 'error' in x or x['n_common'] != 100000: continue
    G[(case(x), design(r))].append(r)
for (c, d), rs in sorted(G.items()):
    print('\n%s | %s | kavg %.2f' % (c, d, rs[0]['res']['kavg']))
    for r in sorted(rs, key=lambda r: (r['res']['ratio'], r['tag'])):
        x = r['res']; det = x['trials'] - x['success'] - x['silent_errors']
        print('  %-24s r%.2f load %.3f ok %d/8 sil %d det %d rnd %5.2f KB %.3f | first %.3f r1 %.3f r2 %.3f later %.3f (ver %.3f) susp %.1f' % (
            r['tag'], x['ratio'], x['load'], x['success'], x['silent_errors'], det, x['avg_rounds'], tot(x),
            x['avg_first_all_KB'], x['avg_r1_KB'], x['avg_r2_KB'], x['avg_rest_KB'] - x['avg_r2_KB'], x['b_verify_KB'], x['avg_suspects']))

print('\n## final seeds 7 / 13 / 424242 (final.jsonl)')
F = collections.defaultdict(dict)
for r in rows('final.jsonl'):
    F[r['tag']][r['res']['seed']] = r['res']
for tag, by in F.items():
    xs = [by[s] for s in sorted(by)]
    n = len(xs)
    m = lambda k: sum(x[k] for x in xs) / n
    print('%-22s KB %s mean %.3f | rounds %.2f | ok %d/%d sil %d det %d | first %.3f r1 %.3f r2 %.3f later %.3f (ver %.3f) susp %.1f' % (
        tag, ' / '.join('%.3f' % tot(x) for x in xs), sum(tot(x) for x in xs) / n, m('avg_rounds'),
        sum(x['success'] for x in xs), sum(x['trials'] for x in xs), sum(x['silent_errors'] for x in xs),
        sum(x['trials'] - x['success'] - x['silent_errors'] for x in xs), m('avg_first_all_KB'), m('avg_r1_KB'),
        m('avg_r2_KB'), m('avg_rest_KB') - m('avg_r2_KB'), m('b_verify_KB'), m('avg_suspects')))

print('\n## reproduction: round3 commands from this binary vs round3/final.jsonl')
R3 = collections.defaultdict(dict)
for l in open(os.path.join(D, '..', '..', 'round3', 'runs', 'final.jsonl')):
    if l.strip():
        r = json.loads(l); R3[r['tag']][r['seed']] = r['res']
for mine, theirs in (('r3_sym', 'sym_combo'), ('r3_asym', 'asy_combo')):
    for s, x in sorted(F.get(mine, {}).items()):
        y = R3[theirs].get(s)
        if y is None: print(mine, s, 'no round3 row'); continue
        keys = [k for k in y if k in x and k != 'avg_secs']
        diff = [k for k in keys if x[k] != y[k]]
        print('%s seed %d vs round3 %s: shared keys %d, differing %d %s' % (mine, s, theirs, len(keys), len(diff), diff[:6]))

print('\n## stress (stress.jsonl, 2 x 64)')
S = collections.defaultdict(list)
for r in rows('stress.jsonl'):
    S[r['tag']].append(r['res'])
for tag, xs in S.items():
    ok = sum(x['success'] for x in xs); tr = sum(x['trials'] for x in xs); sil = sum(x['silent_errors'] for x in xs)
    print('%-24s seeds %s ok %d/%d detected %d silent %d | KB %.3f rounds %.2f' % (
        tag, ','.join(str(x['seed']) for x in xs), ok, tr, tr - ok - sil, sil,
        sum(tot(x) * x['success'] for x in xs) / max(1, ok), sum(x['avg_rounds'] * x['success'] for x in xs) / max(1, ok)))
