# summarise jsonl rows: python3 summ.py file.jsonl [tag-substring]
import json, sys
f = sys.argv[1]; sub = sys.argv[2] if len(sys.argv) > 2 else ""
keys = ["k","ratio","seed","trials","success","silent_errors","detected_failures","sw_fail","avg_rounds","avg_total_best_KB",
        "avg_first_all_KB","avg_r1_KB","avg_r2_KB","avg_rest_KB","avg_verify_KB","avg_suspects","avg_sw_increments",
        "plane0_KB","plane1_KB","plane2_KB","first_ideal_KB","avg_secs"]
short = ["k","rat","seed","n","ok","sil","det","swf","rnd","KB","first","r1","r2","rest","ver","susp","nack","p0","p1","p2","Hy","s"]
print(" ".join(f"{s:>6}" for s in ["tag"] + short))
for line in open(f):
    line=line.strip()
    if not line: continue
    try: d = json.loads(line)
    except Exception as e: print("bad", line[:80]); continue
    if sub and sub not in d.get("tag",""): continue
    vals = []
    for k in keys:
        v = d.get(k, "-")
        vals.append(f"{v:>6.3f}" if isinstance(v, float) else f"{str(v):>6}")
    print(f"{d.get('tag','')[:28]:>28} " + " ".join(vals))
