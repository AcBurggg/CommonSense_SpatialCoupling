import json,sys
keys=sys.argv[1].split(',') if len(sys.argv)>1 else ['tag','seed','ratio','success','silent_errors','detected_failures','avg_rounds','avg_total_best_KB','avg_first_KB','avg_r1_KB','avg_r2_KB','avg_rest_KB','avg_verify_KB','avg_suspects','avg_clip_rows','avg_r1sw_KB','avg_r1raw_KB','avg_r1_nacks','avg_secs']
for line in sys.stdin:
    line=line.strip()
    if not line.startswith('{'): continue
    d=json.loads(line)
    print(' '.join(f"{k}={d.get(k)}" for k in keys))
