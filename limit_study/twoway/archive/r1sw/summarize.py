#!/usr/bin/env python3
# summarize.py [results.jsonl]: per-row table with the per-message breakdown, + per-tag means
import json, sys, collections
f = sys.argv[1] if len(sys.argv) > 1 else 'results.jsonl'
rows = [json.loads(l) for l in open(f) if l.strip()]
print("| tag | seed | ok | silent | detected | rounds | KB | first | r1 | r2 | later+verif | verify(all) | suspects | clip rows |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
agg = collections.defaultdict(list)
for d in rows:
    first = d['avg_first_all_KB']; r1 = d['avg_r1_KB']; r2 = d['avg_r2_KB']; rest = d['avg_rest_KB']
    tot = first + r1 + rest
    later = rest - r2
    print(f"| {d['tag']} | {d['seed']} | {d['success']}/{d['trials']} | {d['silent_errors']} | {d['detected_failures']} | {d['avg_rounds']:.2f} | {tot:.3f} | {first:.3f} | {r1:.3f} | {r2:.3f} | {later:.3f} | {d['avg_verify_KB']:.3f} | {d['avg_suspects']:.1f} | {d.get('avg_clip_rows', 0):.0f} |")
    agg[d['tag']].append((tot, first, r1, r2, later, d['avg_rounds'], d['success'], d['trials'], d['silent_errors']))
print()
print("| tag | seeds | ok | KB | first | r1 | r2 | later+verif | rounds |")
print("|---|---|---|---|---|---|---|---|---|")
for t, v in agg.items():
    n = len(v); m = lambda i: sum(x[i] for x in v) / n
    print(f"| {t} | {n} | {sum(x[6] for x in v)}/{sum(x[7] for x in v)} (silent {sum(x[8] for x in v)}) | {m(0):.3f} | {m(1):.3f} | {m(2):.3f} | {m(3):.3f} | {m(4):.3f} | {m(5):.2f} |")
