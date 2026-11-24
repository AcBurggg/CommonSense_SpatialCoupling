import json,sys
rows=[json.loads(l) for l in open(sys.argv[1])]
R={r['tag']:r['res'] for r in rows}
def cmp(a,b):
    x,y=R[a],R[b]; keys=[k for k in x if k in y and k!='avg_secs']
    diff=[k for k in keys if x[k]!=y[k]]
    print(a,b,'shared keys',len(keys),'diffs',diff[:10])
for a,b in [('sym_cbt_ref','sym_cbt_merged'),('sym_fm_ref','sym_fm_merged')]:
    if a in R and b in R: cmp(a,b)
for t,r in R.items():
    fl=[r.get(k) for k in ('success','silent_errors','avg_rounds','avg_first_all_KB','avg_r1_KB','avg_r2_KB','avg_rest_KB')]
    tot=r['avg_first_all_KB']+r['avg_r1_KB']+r['avg_rest_KB']
    print(t,'ok/silent/rounds/first/r1/r2/rest',fl,'total %.3f'%tot,'verify',r.get('b_verify_KB'),'susp',r.get('avg_suspects'))
