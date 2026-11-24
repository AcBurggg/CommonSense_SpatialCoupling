"""fails_all.py -- every run that stayed wrong after all finishing steps, from the given result files"""
import json, io, sys
for fn in sys.argv[1:]:
    for i, l in enumerate(io.open(fn, encoding='utf-8')):
        l = l.strip()
        if not l.startswith('{'):
            continue
        d = json.loads(l)
        bad = [(f['t'], f['unsat'], f['wrong']) for f in d.get('bp_fails', []) if not f['ok']]
        if bad:
            print('%-16s line %2d n=%d d=%d nd=%.3f x=%.4f ok %d/%d cyc %s : %s' % (fn, i + 1, d['n'], d['d'], d['n'] / d['d'], d['base_over_lb'], d['ok'], d['trials'], d.get('cyc_ok', '-'), bad))
