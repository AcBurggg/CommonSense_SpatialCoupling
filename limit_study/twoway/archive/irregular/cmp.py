import json, sys
# python3 cmp.py FILE_A TAG_A FILE_B TAG_B [seed]: compare the res dicts on all shared keys except avg_secs
def load(f, tag, seed):
    for l in open(f):
        if not l.strip():
            continue
        r = json.loads(l)
        if r['tag'] == tag and (seed is None or r['res'].get('seed') == seed or r.get('seed') == seed):
            return r['res']
    sys.exit('not found %s %s %s' % (f, tag, seed))
seed = int(sys.argv[5]) if len(sys.argv) > 5 else None
a = load(sys.argv[1], sys.argv[2], seed)
b = load(sys.argv[3], sys.argv[4], seed)
keys = [k for k in a if k in b and k != 'avg_secs']
diff = [(k, a[k], b[k]) for k in keys if a[k] != b[k]]
print('%s vs %s seed %s: shared keys %d, diffs %d %s' % (sys.argv[2], sys.argv[4], seed, len(keys), len(diff), diff[:8]))
