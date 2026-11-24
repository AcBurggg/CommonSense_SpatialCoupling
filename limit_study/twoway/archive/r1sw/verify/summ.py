import json,sys
rows=[json.loads(l) for l in open(sys.argv[1]) if l.strip().startswith('{')]
def seed(d):
    for t in d['args'].split():
        if t.startswith('seed='): return t[5:]
K=['success','silent_errors','detected_failures','avg_rounds','avg_total_best_KB','avg_first_KB','avg_r1_KB','avg_r2_KB','avg_rest_KB','avg_verify_KB','avg_clip_rows']
for d in rows:
    print(d['tag'],seed(d),' '.join(f"{k.replace('avg_','')}={d.get(k)}" for k in K))
# repro: compare ref vs repro on same seed and case
by={(d['tag'],seed(d)):d for d in rows}
for (t,s),d in by.items():
    if t.endswith('_repro'):
        ref=by.get((t.replace('_repro','_ref'),s))
        if not ref: continue
        diff=[k for k in ref if k not in('tag','bin','args','avg_secs') and k in d and ref[k]!=d[k]]
        print('REPRO',t,s,'keys',len(ref),'diffs',diff[:10])
print('--- precise totals (first_all + r1 + rest) ---')
import collections
agg=collections.defaultdict(list)
for d in rows:
    f=d['avg_first_all_KB']; r1=d['avg_r1_KB']; r2=d['avg_r2_KB']; rest=d['avg_rest_KB']
    tot=f+r1+rest
    agg[d['tag']].append((tot,d['avg_rounds'],f,r1,r2,rest-r2,d['avg_verify_KB'],d['success'],d['silent_errors'],d['detected_failures']))
    print(f"{d['tag']:12s} {seed(d):>6s} ok={d['success']} silent={d['silent_errors']} det={d['detected_failures']} rounds={d['avg_rounds']} total={tot:.3f} first={f:.3f} r1={r1:.3f} r2={r2:.3f} later+verif={rest-r2:.3f} (verif {d['avg_verify_KB']:.3f})")
for t,v in agg.items():
    n=len(v); m=lambda i: sum(x[i] for x in v)/n
    print(f"MEAN {t:12s} n={n} total={m(0):.3f} rounds={m(1):.2f} first={m(2):.3f} r1={m(3):.3f} r2={m(4):.3f} later+verif={m(5):.3f} verif={m(6):.3f} ok={sum(x[7] for x in v)} silent={sum(x[8] for x in v)} det={sum(x[9] for x in v)}")
