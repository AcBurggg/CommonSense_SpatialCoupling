import json, io, sys
for fn in sys.argv[1:]:
    for l in io.open(fn, encoding='utf-8'):
        d = json.loads(l)
        print('n=%d ones=%d x=%.3f ok %d/%d (bp %d, cycle finish %d, ge %d) core <= %d, cycles <= %d; not rescued: %s' % (
            d['n'], d['d'], d['base_over_lb'], d['ok'], d['trials'], d['ok_bp'], d.get('cyc_ok', 0), d['ge_ok'], d.get('cyc_maxcore', 0), d.get('cyc_maxdim', 0),
            [(f['unsat'], f['wrong']) for f in d['bp_fails'] if not f['ok']]))
