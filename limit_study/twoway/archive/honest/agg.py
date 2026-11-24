import json, collections, sys
rows = [json.loads(l) for l in open(sys.argv[1] if len(sys.argv) > 1 else 'results.jsonl')]
G = collections.defaultdict(list)
for r in rows: G[r['tag']].append(r['res'])
def r3kb(x): return x['avg_first_all_KB'] + x['avg_r1_KB'] + x['avg_rest_KB']
print('%-16s %-14s %6s %6s %7s %7s | %7s %7s %6s %6s %5s %4s %4s | pre/first/r1/r2/rest/ack/wasted' % ('tag','seeds','r3KB','r3rnd','r3ok','r3det','hKB','xLB','msgs','hok','sil','ab','retr'))
for t, xs in G.items():
    n = len(xs); m = lambda f: sum(f(x) for x in xs) / n
    s = ' '.join(str(x['seed']) for x in xs)
    line = '%-16s %-14s %6.3f %6.2f %3d/%-3d %5d |' % (t, s, m(r3kb), m(lambda x: x['avg_rounds']), sum(x['success'] for x in xs), sum(x['trials'] for x in xs), sum(x['detected_failures'] for x in xs))
    if 'h_KB' in xs[0]:
        line += ' %7.3f %7.3f %6.2f %3d/%-3d %3d %3d %3d | %.3f/%.3f/%.3f/%.3f/%.3f/%.4f/%.3f' % (m(lambda x: x['h_KB']), m(lambda x: x['h_over_lb']), m(lambda x: x['h_msgs']),
            sum(x['h_success'] for x in xs), sum(x['h_trials'] for x in xs), sum(x['h_silent'] for x in xs), sum(x['h_aborts'] for x in xs), sum(x['h_retried'] for x in xs),
            m(lambda x: x['h_pre_KB']), m(lambda x: x['h_first_KB']), m(lambda x: x['h_r1_KB']), m(lambda x: x['h_r2_KB']), m(lambda x: x['h_rest_KB']), m(lambda x: x['h_ack_KB']), m(lambda x: x['h_wasted_KB']))
    else:
        line += '  (round3 accounting) first %.3f r1 %.3f r2 %.3f rest %.3f verify %.3f sil %d' % (m(lambda x: x['avg_first_all_KB']), m(lambda x: x['avg_r1_KB']), m(lambda x: x['avg_r2_KB']), m(lambda x: x['avg_rest_KB'] - x['avg_r2_KB']), m(lambda x: x['b_verify_KB']), sum(x['silent_errors'] for x in xs))
    print(line)
    for x in xs:
        if n > 1 and 'h_KB' in x: print('      seed %-7s r3 %.3f KB %.2f rnd | honest %.3f KB %.2f msgs ok %d/%d sil %d aborts %d retried %d d1rms %.3f d2rms %.4f eff %.2f' % (x['seed'], r3kb(x), x['avg_rounds'], x['h_KB'], x['h_msgs'], x['h_success'], x['h_trials'], x['h_silent'], x['h_aborts'], x['h_retried'], x['h_d1_rms'], x['h_d2_rms'], x['h_eff_ratio']))
        elif n > 1: print('      seed %-7s r3 %.3f KB %.2f rnd ok %d/%d' % (x['seed'], r3kb(x), x['avg_rounds'], x['success'], x['trials']))
