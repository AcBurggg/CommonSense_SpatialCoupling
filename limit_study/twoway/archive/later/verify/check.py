import json, sys
rows = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
by = {}
for r in rows: by[(r['tag'], r['seed'])] = r
# reproduction: cbt vs later_off
for case in ['sym', 'asym']:
    for (t, s), r in sorted(by.items()):
        if t != case + '_cbt': continue
        o = by.get((case + '_later_off', s))
        if not o: continue
        diff = [k for k in r if k not in ('tag', 'bin', 'args', 'avg_secs') and k in o and r[k] != o[k]]
        print('REPRO', case, s, 'IDENTICAL' if not diff else 'DIFF ' + str(diff[:10]), 'keys', len(r))
print()
cols = ['success', 'silent_errors', 'avg_rounds', 'avg_total_best_KB', 'b_first_KB', 'b_r1_KB', 'b_later_res_KB', 'b_verify_KB', 'b_hash_KB', 'avg_sw_msgs', 'avg_end_verify_msgs', 'avg_suspects', 'avg_pool', 'avg_pre_no', 'avg_end_skips', 'sa_mismatch', 'missed_total']
print('tag seed ' + ' '.join(cols))
for (t, s), r in sorted(by.items()):
    det = r['trials'] - r['success'] - r['silent_errors']
    bsum = sum(r.get(k, 0) for k in ['b_first_KB', 'b_r1_KB', 'b_later_res_KB', 'b_verify_KB', 'b_hash_KB'])
    print(t, s, ' '.join(str(r.get(c, '-')) for c in cols), 'det', det, 'bsum %.3f' % bsum)
print()
import collections
agg = collections.defaultdict(list)
for (t, s), r in by.items(): agg[t].append(r)
for t, rs in sorted(agg.items()):
    n = len(rs)
    print('%-22s seeds %d ok %d/%d silent %d KB %.4f rounds %.3f verify %.4f [%s]' % (t, n, sum(r['success'] for r in rs), sum(r['trials'] for r in rs), sum(r['silent_errors'] for r in rs),
        sum(r['avg_total_best_KB'] for r in rs) / n, sum(r['avg_rounds'] for r in rs) / n, sum(r.get('b_verify_KB', 0) for r in rs) / n,
        ' '.join('%.3f/%.2f' % (r['avg_total_best_KB'], r['avg_rounds']) for r in sorted(rs, key=lambda r: r['seed']))))
