import json, sys
for fn in sys.argv[1:]:
    for line in open(fn):
        line = line.strip()
        if not line.startswith('{'): continue
        d = json.loads(line)
        fails = d.get('bp_fails', [])
        fs = ' '.join('%d/%d%s' % (f['unsat'], f['wrong'], '' if f['ok'] else '!') for f in fails)
        print('n=%d d=%d %-9s w=%.2f r=%.3f kavg=%.2f ok %d/%d (bp %d, fin %d, ge %d, cyc %d, top %d, silent %d) it %.0f %.0fs base %.4f avg %.4f | %s | %s' % (
            d['n'], d['d'], d['matrix'], d['wfrac'], d['ratio'], d['kavg'], d['ok'], d['trials'], d['ok_bp'], d['fin_ok'], d.get('ge_ok', 0), d.get('cyc_ok', 0), d['topups'], d['silent'],
            d['avg_iters'], d['avg_secs'], d['base_over_lb'], d['cost_over_lb'], d['kdist'], fs))
