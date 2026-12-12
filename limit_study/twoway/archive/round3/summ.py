import json,sys,collections
rows=[json.loads(l) for l in open(sys.argv[1])]
G=collections.defaultdict(list)
for r in rows:
    x=r['res']; tot=x['avg_first_all_KB']+x['avg_r1_KB']+x['avg_rest_KB']
    det=x['trials']-x['success']-x['silent_errors']
    print('%-10s %7d ok %d/%d silent %d det %d rounds %.2f KB %.3f first %.3f r1 %.3f r2 %.3f later %.3f verify %.3f susp %.1f clip %.1f secs %.1f'%(
      r['tag'],r['seed'],x['success'],x['trials'],x['silent_errors'],det,x['avg_rounds'],tot,x['avg_first_all_KB'],x['avg_r1_KB'],x['avg_r2_KB'],
      x['avg_rest_KB']-x['avg_r2_KB'],x.get('b_verify_KB',0),x.get('avg_suspects',0),x.get('avg_clip_rows',0),x['avg_secs']))
    grp=r['tag']+('_fresh' if r['seed'] in (31337,2718,555) else '_final')
    G[grp].append((tot,x['avg_rounds'],x['success'],x['trials'],x['silent_errors'],x['avg_first_all_KB'],x['avg_r1_KB'],x['avg_r2_KB'],x['avg_rest_KB']-x['avg_r2_KB'],x.get('b_verify_KB',0)))
print()
for g,v in sorted(G.items()):
    n=len(v); m=[sum(t[i] for t in v)/n for i in range(10)]
    print('%-18s seeds %d  KB %.3f rounds %.2f ok %d/%d silent %d | first %.3f r1 %.3f r2 %.3f later+verif %.3f (verify %.3f)'%(g,n,m[0],m[1],sum(t[2] for t in v),sum(t[3] for t in v),sum(t[4] for t in v),m[5],m[6],m[7],m[8],m[9]))
