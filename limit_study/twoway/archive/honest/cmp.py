import json,sys,collections
rows=[json.loads(l) for l in open(sys.argv[1])]
G=collections.defaultdict(dict)
for r in rows: G[r['tag']][r['bin']]=r['res']
def pairs(s):
    # parse a JSON line keeping duplicate keys in order
    return json.loads(json.dumps(s))
for tag,d in G.items():
    if 'round3' not in d or 'honest' not in d: print(tag,'incomplete'); continue
    a,b=d['round3'],d['honest']
    shared=[k for k in a if k in b and k!='avg_secs']
    diff=[k for k in shared if a[k]!=b[k]]
    print(tag,'shared',len(shared),'diff',diff)
