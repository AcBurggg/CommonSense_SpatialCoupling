import sys,json
# show.py file [tag-substring] : print key fields + per_msg of each JSON line
f=sys.argv[1]; sub=sys.argv[2] if len(sys.argv)>2 else ''
for line in (sys.stdin if f=='-' else open(f)):
    line=line.strip()
    if not line or sub not in line: continue
    d=json.loads(line)
    keys=['tag','seed','ratio','success','silent_errors','detected_failures','avg_rounds','avg_total_best_KB','avg_first_KB','avg_r1_KB','avg_r2_KB','avg_rest_KB','avg_verify_KB','avg_suspects','avg_pairs_found','avg_final_KB','avg_verify_msgs','avg_sw_increments','avg_pq','avg_pq_true','b_first_KB','b_r1_KB','b_later_res_KB','b_verify_KB','b_hash_KB','avg_sw_msgs','avg_end_verify_msgs']
    print(' '.join(f"{k}={d[k]}" for k in keys if k in d))
    for k in d:
        if k.startswith('L_'): print('   ',k,d[k])
    for m in d.get('per_msg',[]): print('   ',m)
