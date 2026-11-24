import json,sys,collections
# mean over seeds per tag: usage group.py file [file...]
G=collections.OrderedDict()
for f in sys.argv[1:]:
    for l in open(f):
        r=json.loads(l); x=r['res']
        if 'error' in x: continue
        tot=x['avg_first_all_KB']+x['avg_r1_KB']+x['avg_rest_KB']; v=x.get('b_verify_KB',0)
        G.setdefault(r['tag'],[]).append(dict(seed=r['seed'],tot=tot,rnd=x['avg_rounds'],ok=x['success'],n=x['trials'],sil=x['silent_errors'],
          first=x['avg_first_all_KB'],r1=x['avg_r1_KB'],r2=x['avg_r2_KB'],later=x['avg_rest_KB']-x['avg_r2_KB']-v,ver=v,susp=x.get('avg_suspects',0),swm=x.get('avg_sw_msgs',0)))
for t,v in G.items():
    n=len(v); m=lambda k: sum(e[k] for e in v)/n
    per=' / '.join('%.3f'%e['tot'] for e in v); rr=' / '.join('%.2f'%e['rnd'] for e in v)
    print('%-22s seeds %s | KB %s mean %.3f | rnd %s mean %.2f | ok %d/%d sil %d det %d | first %.3f r1 %.3f r2 %.3f later %.3f ver %.3f susp %.1f swmsgs %.2f'%(
      t,','.join(str(e['seed']) for e in v),per,m('tot'),rr,m('rnd'),sum(e['ok'] for e in v),sum(e['n'] for e in v),sum(e['sil'] for e in v),
      sum(e['n']-e['ok']-e['sil'] for e in v),m('first'),m('r1'),m('r2'),m('later'),m('ver'),m('susp'),m('swm')))
