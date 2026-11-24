import json, sys
# python3 cmp.py FILE_A TAG_A[@bin] FILE_B TAG_B[@bin] [seed] : compare res dicts on all shared keys except avg_secs
def load(f, tag, seed):
    bin = None
    if '@' in tag: tag, bin = tag.split('@')
    for l in open(f):
        if not l.strip(): continue
        r = json.loads(l)
        if r['tag'] == tag and (bin is None or r.get('bin') == bin) and (seed is None or r['res'].get('seed', r.get('seed')) == seed):
            return r['res']
    sys.exit('not found %s %s %s' % (f, tag, seed))
seed = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != '-' else None
a = load(sys.argv[1], sys.argv[2], seed); b = load(sys.argv[3], sys.argv[4], seed)
skip = {'avg_secs', 'variant4', 'variant5'}
keys = [k for k in a if k in b and k not in skip]
diff = [(k, a[k], b[k]) for k in keys if a[k] != b[k]]
print('%s:%s vs %s:%s seed %s: shared keys %d, diffs %d %s' % (sys.argv[1].split('/')[-1], sys.argv[2], sys.argv[3].split('/')[-1], sys.argv[4], seed, len(keys), len(diff), diff[:8]))
