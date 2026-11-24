import json,sys
keys=['success','silent_errors','avg_rounds','avg_total_best_KB','avg_first_KB','avg_residual_best_KB','avg_finger_KB','avg_resolve_KB','avg_deferred','avg_diff_blocks','avg_filtered','avg_dfs_fixed','avg_secs']
short={'success':'ok','silent_errors':'sil','avg_rounds':'rnd','avg_total_best_KB':'TOT','avg_first_KB':'first','avg_residual_best_KB':'res','avg_finger_KB':'fing','avg_resolve_KB':'rslv','avg_deferred':'defer','avg_diff_blocks':'dblk','avg_filtered':'filt','avg_dfs_fixed':'dfs','avg_secs':'s'}
tag=sys.argv[1] if len(sys.argv)>1 else ''
for line in sys.stdin:
    line=line.strip()
    if not line.startswith('{'): continue
    d=json.loads(line)
    print(tag, 'r=%.1f'%d['ratio'], ' '.join('%s=%s'%(short[k],d[k]) for k in keys), flush=True)
