# r3_* rows of results.jsonl (honest binary, flags off) vs round3's own final.jsonl (same seeds): all shared fields
import json
ref = {}
for l in open('../../round3/runs/final.jsonl'):
    r = json.loads(l)
    ref[(r['tag'].replace('_combo', ''), r['res']['seed'])] = r['res']
for l in open('results.jsonl'):
    r = json.loads(l)
    if not r['tag'].startswith('r3_'): continue
    x = r['res']; k = (r['tag'][3:], x['seed'])
    if k not in ref: continue
    a = ref[k]; sh = [f for f in a if f in x and f not in ('avg_secs', 'per_msg')]
    d = [f for f in sh if a[f] != x[f]]
    print(r['tag'], x['seed'], 'shared', len(sh), 'differ', d)
