import json, sys, re
# summary of result lines: python3 summ.py FILE [tag-regex]   ('-' = stdin)
src = sys.stdin if sys.argv[1] == '-' else open(sys.argv[1])
pat = re.compile(sys.argv[2]) if len(sys.argv) > 2 else None
for line in src:
    line = line.strip()
    if not line:
        continue
    r = json.loads(line)
    if pat and not pat.search(r['tag']):
        continue
    x = r['res']
    if 'error' in x:
        print('%-28s ERROR' % r['tag']); continue
    tot = x['avg_first_all_KB'] + x['avg_r1_KB'] + x['avg_rest_KB']
    det = x['trials'] - x['success'] - x['silent_errors']
    seed = x.get('seed', '?')
    print('%-30s s%-6s %s r%.2f ok %2d/%2d sil %d det %d rnd %5.2f KB %.3f | first %.3f r1 %.3f r2 %.3f later %.3f ver %.3f | susp %5.1f clip %5.1f sec %5.1f' % (
        r['tag'], seed, x.get('kdist', '') or ('k%d' % x['k']), x['ratio'], x['success'], x['trials'], x['silent_errors'], det,
        x['avg_rounds'], tot, x['avg_first_all_KB'], x['avg_r1_KB'], x['avg_r2_KB'],
        x['avg_rest_KB'] - x['avg_r2_KB'], x.get('b_verify_KB', 0), x.get('avg_suspects', 0),
        x.get('avg_clip_rows', 0), x['avg_secs']))
