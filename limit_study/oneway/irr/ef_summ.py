"""ef_summ.py -- one line per batch: exact runs, and which step finished the runs BP alone did not"""
import json, io, sys
for fn in sys.argv[1:]:
    for l in io.open(fn, encoding='utf-8'):
        l = l.strip()
        if not l.startswith('{'):
            continue
        d = json.loads(l)
        bad = [(f['unsat'], f['wrong']) for f in d['bp_fails'] if not f['ok']]
        print('n=%-8d ones=%-7d n/d=%-7.3f x=%.4f ok %2d/%-2d | bp %2d, flip %d, cycle %d, ge %d, erasure %d (core<=%d, inact<=%d, free<=%d, %.1f s) | %.0f it, %.0f s | not rescued: %s' % (
            d['n'], d['d'], d['n'] / d['d'], d['base_over_lb'], d['ok'], d['trials'], d['ok_bp'], d['fin_ok'], d.get('cyc_ok', 0), d['ge_ok'],
            d.get('ef_ok', 0), d.get('ef_maxcore', 0), d.get('ef_maxinact', 0), d.get('ef_maxfree', 0), d.get('ef_maxsecs', 0), d['avg_iters'], d['avg_secs'], bad if len(bad) <= 6 else '%d runs, first %s' % (len(bad), bad[:4])))
