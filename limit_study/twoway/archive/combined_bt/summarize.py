#!/usr/bin/env python3
# summarize.py: prints the NOTES.md tables from sweep.jsonl, results.jsonl, stress.jsonl
import json, os, collections
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
def load(f):
    p = os.path.join(D, f)
    return [json.loads(l) for l in open(p) if l.strip()] if os.path.exists(p) else []
def row(d):
    return (f"| {d['tag']} | {d['seed']} | {d['ratio']:.2f} | {d['success']}/{d['trials']} | {d.get('detected_failures', d['trials']-d['success']-d['silent_errors'])} | {d['silent_errors']} "
            f"| {d['avg_rounds']:.2f} | {d['avg_total_best_KB']:.3f} | {d['avg_first_KB']:.3f} | {d.get('avg_r1_KB', float('nan')):.3f} "
            f"| {d['avg_total_best_KB']-d['avg_first_KB']-d.get('avg_r1_KB',0):.3f} | {d['avg_verify_KB']:.3f} | {d['avg_suspects']:.1f} | {d['avg_sw_increments']:.2f} |")
H = "| tag | seed | ratio | ok | detected | silent | rounds | KB | first | r1 | rest | verify | suspects | SW NACKs |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
def r1_of(d):  # combined binary has no avg_r1_KB: take it from the trace (round 1 res + ver)
    if 'avg_r1_KB' in d: return d
    for m in d.get('per_msg', []):
        if m['r'] == 1: d['avg_r1_KB'] = (m['res'] + m['ver'] + m['hdr'] + m['fing']) / 8000
    return d
print("## sweep (seed 1)\n" + H)
for d in load('sweep.jsonl'): print(row(r1_of(d)))
res = [r1_of(d) for d in load('results.jsonl')]
print("\n## final per seed\n" + H)
for d in res: print(row(d))
print("\n## final means over seeds (KB averaged over successful trials of each seed)")
g = collections.OrderedDict()
for d in res: g.setdefault(d['tag'], []).append(d)
print("| tag | ratio | seeds | ok | silent | rounds | KB | x LB | first | r1 | rest |\n|---|---|---|---|---|---|---|---|---|---|---|")
for t, L in g.items():
    m = lambda k: sum(x[k] for x in L) / len(L)
    print(f"| {t} | {L[0]['ratio']:.2f} | {','.join(str(x['seed']) for x in L)} | {sum(x['success'] for x in L)}/{sum(x['trials'] for x in L)} | {sum(x['silent_errors'] for x in L)} "
          f"| {m('avg_rounds'):.2f} | {m('avg_total_best_KB'):.3f} | {m('avg_total_best_KB')/L[0]['lower_bound_KB']:.2f} | {m('avg_first_KB'):.3f} | {m('avg_r1_KB'):.3f} | {m('avg_total_best_KB')-m('avg_first_KB')-m('avg_r1_KB'):.3f} |")
print("\n## stress\n| tag | ratio | seed | ok | detected | silent | missed pairs | pairs left | sa_mismatch | max S_A | rounds | KB | suspects |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for d in load('stress.jsonl'):
    print(f"| {d['tag']} | {d['ratio']:.2f} | {d['seed']} | {d['success']}/{d['trials']} | {d['trials']-d['success']-d['silent_errors']} | {d['silent_errors']} | {d['missed_total']:.0f} | {d['pairs_left_total']:.0f} | {d['sa_mismatch']:.0f} | {d['max_SA']} | {d['avg_rounds']:.2f} | {d['avg_total_best_KB']:.3f} | {d['avg_suspects']:.1f} |")
