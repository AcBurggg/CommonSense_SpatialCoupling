import json,sys
# compare tune/repro.jsonl against round3/final.jsonl on shared keys (excluding avg_secs)
a=[json.loads(l) for l in open(sys.argv[1])]
b=[json.loads(l) for l in open(sys.argv[2])]
m={'sym_r3':'sym_combo','asy_r3':'asy_combo'}
for r in a:
    ref=[x for x in b if x['tag']==m.get(r['tag'],r['tag']) and x['seed']==r['seed']]
    if not ref: continue
    x,y=r['res'],ref[0]['res']
    keys=[k for k in x if k in y and k!='avg_secs']
    diff=[(k,x[k],y[k]) for k in keys if x[k]!=y[k]]
    print(r['tag'],r['seed'],'shared',len(keys),'diffs',diff[:8])
