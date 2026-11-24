import json,sys,os
D=os.path.dirname(os.path.abspath(__file__))+'/'
f=sys.argv[1] if len(sys.argv)>1 else D+'runs/results.jsonl'
rows=[json.loads(l) for l in open(f) if l.strip()]
def tot(d): return d['b_first_KB']+d['b_r1_KB']+d['b_later_res_KB']+d['b_verify_KB']+d['b_hash_KB']
print('%-20s %7s %5s %4s %4s %6s %6s %6s %6s %6s %6s %6s %5s %5s %5s'%('tag','seed','ok','sil','det','rounds','KB','first','r1','laterR','verify','hash','sw','endv','susp'))
by={}
for d in rows:
    print('%-20s %7s %5s %4d %4d %6.2f %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f %5.2f %5.2f %5.1f'%(d['tag'],d['seed'],'%d/%d'%(d['success'],d['trials']),d['silent_errors'],d['detected_failures'],d['avg_rounds'],tot(d),d['b_first_KB'],d['b_r1_KB'],d['b_later_res_KB'],d['b_verify_KB'],d['b_hash_KB'],d['avg_sw_msgs'],d['avg_end_verify_msgs'],d['avg_suspects']))
    by.setdefault(d['tag'],[]).append(d)
print('\nmeans over seeds')
for t,L in by.items():
    n=len(L); m=lambda k: sum(x[k] for x in L)/n
    print('%-20s n=%d ok=%d/%d rounds %.2f KB %.3f first %.3f r1 %.3f laterR %.3f verify %.3f hash %.3f sw %.2f endv %.2f susp %.1f pq %.1f pre_no %.1f'%(t,n,sum(x['success'] for x in L),sum(x['trials'] for x in L),m('avg_rounds'),sum(tot(x) for x in L)/n,m('b_first_KB'),m('b_r1_KB'),m('b_later_res_KB'),m('b_verify_KB'),m('b_hash_KB'),m('avg_sw_msgs'),m('avg_end_verify_msgs'),m('avg_suspects'),m('avg_pq'),m('avg_pre_no')))
