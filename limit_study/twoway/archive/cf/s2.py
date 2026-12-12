import json, sys
for fn in sys.argv[1:]:
    for line in open(fn):
        line = line.strip()
        if not line.startswith('{'): continue
        d = json.loads(line)
        print('%s\n  ok %d/%d det %d sil %d tmo %d cab %d | %.3f KB = %.3fx LB | msgs %.2f %s | levels %.2f hashes %.2f %.1fs' % (
            d['args'][:200], d['ok'], d['trials'], d['detected'], d['silent'], d['timeout'], d['coarse_abort'], d['avg_KB'], d['over_lb'],
            d['avg_msgs'], d['msg_hist'], d['avg_levels'], d['avg_hashes'], d['avg_secs']))
        for L in d['levels']:
            print('   L%d runs %2.0f t0 %.1f l %6.0f (s %.0f d %.0f) true %.1f/%.1f est %.1f/%.1f | coarse %.3f KB /Hemp %.3f /Hm %.3f p %.0f/%.0f/%.0f Hm %.0f/%.0f/%.0f bpf %s osd %.2f nack %.2f | sign %.3f fS %.3f fR %.3f fl %.3f (info %.3f) flagged %.2f bad %.2f WU %.3f push %.2f dhw %.2f hid %.3f/%.3f zf %.2f ver %.2f vfail %.2f vKB %.3f' % (
                L['id'], L['runs'], L['t0'], L['l'], L['l_sparse'], L['l_dense'], L['trueA'], L['trueB'], L['rA'], L['rB'], L['coarse_KB'], L['coarse_over_Hemp'], L['coarse_over_Hmodel'],
                L['p0_bits'], L['p1_bits'], L['p2_bits'], L['p0_Hm'], L['p1_Hm'], L['p2_Hm'], L['bpfail'], L['osd'], L['nacks'],
                L['sign_KB'], L['fineS_KB'], L['fineR_KB'], L['flag_KB'], L['fine_info_KB'], L['flagged'], L['flagged_bad'], L['wrong_unflagged'], L['pushed'], L['dh_wrong'], L['hidden_exp'], L['hidden_true'], L['zfail'], L['nver'], L['vfail'], L['ver_KB']))
