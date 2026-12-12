import json, os
# later/sim with new flags off vs the stored combined_bt final rows (same seeds, same args except threads)
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'
cb=[json.loads(l) for l in open(D+'combined_bt/runs/results.jsonl') if l.strip()]
me=[json.loads(l) for l in open(D+'later/runs/results.jsonl') if l.strip()]
pairs={'sym_cbt_off':'sym_btp','asym_cbt_off':'asym_btp','sym_cbt_sw112':'sym_btp_sw112'}
allok=True
for m in me:
    t=pairs.get(m['tag'])
    if not t: continue
    c=[x for x in cb if x['tag']==t and x['seed']==m['seed']]
    if not c: print(m['tag'],m['seed'],'no stored row'); continue
    c=c[-1]
    diff=[k for k in c if k not in ('avg_secs','tag','bin','args') and c[k]!=m.get(k)]
    print(m['tag'],m['seed'],'vs',t,'IDENTICAL (%d keys)'%len(c) if not diff else 'DIFF '+str([(k,c[k],m.get(k)) for k in diff][:5]))
    allok&=not diff
print('ALL IDENTICAL' if allok else 'MISMATCH')
