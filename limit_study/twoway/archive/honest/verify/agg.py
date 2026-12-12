import json, collections, sys, os
V=os.path.dirname(os.path.abspath(__file__))+'/'
rows=[json.loads(l) for l in open(V+'results.jsonl') if l.strip()]
def r3kb(x): return x['avg_first_all_KB']+x['avg_r1_KB']+x['avg_rest_KB']
G=collections.OrderedDict()
for r in rows: G.setdefault(r['tag'],[]).append(r)
for t,rs in G.items():
    print('==',t)
    for r in rs:
        x=r['res']
        if x is None: print('   seed',r['seed'],'NULL'); continue
        s='   seed %-6s %-3s r3view %.3f KB %.2f rnd ok %d/%d det %d sil %d | first %.3f r1 %.3f r2 %.3f rest %.3f'%(r['seed'],r['bin'],r3kb(x),x['avg_rounds'],x['success'],x['trials'],x['detected_failures'],x['silent_errors'],x['avg_first_all_KB'],x['avg_r1_KB'],x['avg_r2_KB'],x['avg_rest_KB']-x['avg_r2_KB'])
        if 'h_KB' in x:
            s+='\n        HONEST %.3f KB (ok-only %.3f) %.2f msgs ok %d/%d sil %d gaveup %d firsttry %d ab %d swf %d det %d retr %d | pre %.3f first %.3f r1 %.3f r2 %.3f rest %.3f ack %.4f wasted %.3f | d1rms %.3f dp0 %.4f d2 %.4f eff %.2f'%(x['h_KB'],x['h_KB_ok'],x['h_msgs'],x['h_success'],x['h_trials'],x['h_silent'],x['h_gaveup'],x['h_first_try_ok'],x['h_aborts'],x['h_swfails'],x['h_detected'],x['h_retried'],x['h_pre_KB'],x['h_first_KB'],x['h_r1_KB'],x['h_r2_KB'],x['h_rest_KB'],x['h_ack_KB'],x['h_wasted_KB'],x['h_d1_rms'],x['h_dp0_rms'],x['h_d2_rms'],x['h_eff_ratio'])
        print(s)
    xs=[r['res'] for r in rs if r['res']]
    if xs:
        m=lambda f: sum(f(x) for x in xs)/len(xs)
        line='   MEAN r3view %.3f rnd %.2f'%(m(r3kb),m(lambda x:x['avg_rounds']))
        if 'h_KB' in xs[0]: line+=' | honest %.3f KB %.2f msgs  xLB %.3f'%(m(lambda x:x['h_KB']),m(lambda x:x['h_msgs']),m(lambda x:x['h_over_lb']))
        print(line)
# field-by-field compare r3bin vs off on same seed
print('== reproduction (round3 binary vs honest binary flags off)')
idx={(r['tag'],r['seed']):r['res'] for r in rows}
for c in ('sym','asy'):
    for s in (31337,2718,555):
        a=idx.get(('r3bin_'+c,s)); b=idx.get(('off_'+c,s))
        if a and b:
            sh=[k for k in a if k in b and k!='avg_secs' and 'secs' not in k and 'time' not in k]
            diff=[k for k in sh if a[k]!=b[k]]
            print('  ',c,s,'shared',len(sh),'diff',diff)
