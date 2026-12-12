import json, sys, collections
f = sys.argv[1]
rows = [json.loads(l) for l in open(f) if l.strip()]
g = collections.OrderedDict()
for d in rows:
    ok = d['success']
    if ok:
        first = d["plane0_KB"] + d["plane1_KB"] + d["plane2_KB"]
        later = d["avg_rest_KB"] - d["avg_verify_KB"]
        print("%-24s %-4s seed %-6d %2d/%2d silent %d det %d rounds %.2f KB %.3f | first %.3f r1 %.3f later %.3f verif %.3f | NACK %.2f susp %.1f" % (
            d['tag'], d['bin'], d['seed'], ok, d['trials'], d['silent_errors'], d['detected_failures'], d['avg_rounds'],
            d['avg_total_best_KB'], first, d['avg_r1_KB'], later, d['avg_verify_KB'], d['avg_sw_increments'], d['avg_suspects']))
    else:
        print("%-24s %-4s seed %-6d 0/%d silent %d det %d" % (d['tag'], d['bin'], d['seed'], d['trials'], d['silent_errors'], d['detected_failures']))
    g.setdefault((d['tag'], d['bin']), []).append(d)
print()
for (t, b), ds in g.items():
    okd = [d for d in ds if d['success']]
    ok = sum(d['success'] for d in ds); n = sum(d['trials'] for d in ds)
    if not okd: print(t, b, "%d/%d" % (ok, n)); continue
    w = lambda k: sum(d[k] * d['success'] for d in okd) / sum(d['success'] for d in okd)
    print("%-24s %-4s %3d/%3d silent %d det %d  KB %.3f rounds %.2f" % (t, b, ok, n, sum(d['silent_errors'] for d in ds), sum(d['detected_failures'] for d in ds), w('avg_total_best_KB'), w('avg_rounds')))
# field-for-field: fm vs cbt with flags off
skip = {"tag", "bin", "args", "avg_secs"}
for d in rows:
    if d['bin'] == 'fm' and 'cbt' in d['tag']:
        for c in rows:
            if c['bin'] == 'cbt' and c['tag'] == d['tag'] and c['seed'] == d['seed']:
                diff = [k for k in c if k not in skip and c[k] != d.get(k, '<missing>')]
                print("repro", d['tag'], d['seed'], len([k for k in c if k not in skip]), "IDENTICAL" if not diff else "DIFF %s" % diff[:6])
