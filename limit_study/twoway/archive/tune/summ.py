import json,sys,collections
# usage: summ.py file [tag-substring ...]
rows=[json.loads(l) for l in open(sys.argv[1]) if l.strip()]
flt=sys.argv[2:]
for r in rows:
    if flt and not any(f in r['tag'] for f in flt): continue
    x=r['res']
    if 'error' in x: print('%-28s %7s ERROR'%(r['tag'],r['seed'])); continue
    tot=x['avg_first_all_KB']+x['avg_r1_KB']+x['avg_rest_KB']
    det=x['trials']-x['success']-x['silent_errors']
    print('%-30s %7s ok %3d/%3d sil %d det %2d rnd %5.2f KB %.3f | first %.3f r1 %.3f r2 %.3f later %.3f ver %.3f | susp %5.1f clip %5.1f inc %.2f'%(
      r['tag'],r['seed'],x['success'],x['trials'],x['silent_errors'],det,x['avg_rounds'],tot,x['avg_first_all_KB'],x['avg_r1_KB'],x['avg_r2_KB'],
      x['avg_rest_KB']-x['avg_r2_KB']-x.get('b_verify_KB',0),x.get('b_verify_KB',0),x.get('avg_suspects',0),x.get('avg_clip_rows',0),x.get('avg_sw_increments',0)))
