import json, sys
keys = ['a','b','c','eta0','eta2','est','seed','trials','ok','flagged','silent','fail_m1','fail_m2','fail_amb','fail_hid','fail_final','avg_KB','over_lb','avg_msgs','msgs_hist','top1','top2','KB_m1','KB_m2','KB_m3','KB_top','namb','r1','secs']
for fn in sys.argv[1:]:
    for line in open(fn):
        line = line.strip()
        if not line.startswith('{'): continue
        d = json.loads(line)
        f = 1.0 if d.get('kb_bits') == 8000 else 8192.0 / 8000.0   # older files: 1 KB = 8192 bits
        for k in ('avg_KB', 'KB_m1', 'KB_m2', 'KB_m3', 'KB_m4', 'KB_top', 'lb_KB', 'KB_list'):
            if k in d: d[k] *= f
        # runs with the repair pass (repair=1): trials in which the second finder ran / which it did not save,
        # and the suspects per trial
        rep = ' | repair: second finder in %d, not saved %d, suspects %.2f' % (d['repaired'], d['fail_rep'], d['susp']) if d.get('repair') else ''
        print('n=%d a=%d b=%d c=%g eta0=%.3f eta2=%.3f est=%.2f seed=%d | ok %d/%d flagged %d silent %d (m1 %d m2 %d amb %d hid %d fin %d) | %.3f KB = %.3fx LB | msgs %.2f %s | top %d/%d | m1 %.3f m2 %.3f m3 %.3f top %.3f | amb %.0f r1 %.2f | %.0fs%s' % (
            d['n'], d['a'], d['b'], d['c'], d['eta0'], d['eta2'], d['est'], d['seed'], d['ok'], d['trials'], d['flagged'], d['silent'],
            d['fail_m1'], d['fail_m2'], d['fail_amb'], d['fail_hid'], d['fail_final'], d['avg_KB'], d['over_lb'], d['avg_msgs'],
            json.dumps(d['msgs_hist']).replace('"', ''), d['top1'], d['top2'], d['KB_m1'], d['KB_m2'], d['KB_m3'], d['KB_top'], d['namb'], d['r1'], d['secs'], rep))
