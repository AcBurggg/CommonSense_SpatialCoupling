import json, sys, re
# python3 summ.py FILE [tag-regex] : one line per row (flattering view; honest h_* appended when present)
src = sys.stdin if sys.argv[1] == '-' else open(sys.argv[1])
pat = re.compile(sys.argv[2]) if len(sys.argv) > 2 else None
for line in src:
    line = line.strip()
    if not line: continue
    r = json.loads(line)
    if pat and not pat.search(r['tag']): continue
    x = r['res']
    if 'error' in x: print('%-30s ERROR' % r['tag']); continue
    tot = x['avg_first_all_KB'] + x['avg_r1_KB'] + x['avg_rest_KB']
    det = x['trials'] - x['success'] - x['silent_errors']
    s = '%-28s %-3s s%-6s %s r%.3f ok %3d/%3d sil %d det %2d rnd %5.2f KB %.3f | first %.3f r1 %.3f r2 %.3f later %.3f ver %.3f | susp %5.1f swm %.2f' % (
        r['tag'], r['bin'], x.get('seed', '?'), x.get('kdist', '') or ('k%d' % x['k']), x['ratio'], x['success'], x['trials'],
        x['silent_errors'], det, x['avg_rounds'], tot, x['avg_first_all_KB'], x['avg_r1_KB'], x['avg_r2_KB'],
        x['avg_rest_KB'] - x['avg_r2_KB'], x.get('b_verify_KB', 0), x.get('avg_suspects', 0), x.get('avg_sw_msgs', 0))
    if 'h_KB' in x:
        s += ' || H %.3f KB %.2f msgs ok %d sil %d ab %d retr %d pre %.3f first %.3f r1 %.3f r2 %.3f rest %.3f waste %.3f d1rms %.3f eff %.2f' % (
            x['h_KB'], x['h_msgs'], x['h_success'], x['h_silent'], x['h_aborts'], x['h_retried'], x['h_pre_KB'], x['h_first_KB'],
            x['h_r1_KB'], x['h_r2_KB'], x['h_rest_KB'], x['h_wasted_KB'], x['h_d1_rms'], x['h_eff_ratio'])
    print(s)
