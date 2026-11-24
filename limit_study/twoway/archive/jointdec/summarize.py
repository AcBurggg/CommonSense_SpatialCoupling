#!/usr/bin/env python3
"""Print a markdown table of results.jsonl (one JSON line per config)."""
import json, sys, os

path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "runs", "results.jsonl")
rows = [json.loads(l) for l in open(path) if l.strip()]
print("| case | matrix | decoder | smf | verify | cf | ratio | ok | silent | rounds | total KB | x LB | first | resid | finger | resolve | verify KB | pairs | suspects | s/trial |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for d in rows:
    case = "sym" if d["dA"] == d["dB"] else f"asym {d['dA']}/{d['dB']}"
    mat = "uniform" if d["matrix"] == "uniform" else f"sc {d['wfrac']:.2f}"
    dec = d["decoder"]  # (the JSON line does not record decimation; see NOTES.md for which row used it)
    if d["decoder"] in ("bp", "jd") and d.get("noise") not in (None, "-"):
        dec += f"({d['noise']})"
    ok = f"{d['success']}/{d['trials']}"
    if d["success"]:
        print(f"| {case} | {mat} | {dec} | {d['smf']} | {d['verify']} | {d['commit_first'] if d['commit_first'] >= 0 else '-'} | {d['ratio']:.1f} | {ok} | {d['silent_errors']} | "
              f"{d['avg_rounds']:.2f} | **{d['avg_total_best_KB']:.2f}** | {d['total_best_over_lb']:.2f} | {d['avg_first_KB']:.2f} | "
              f"{d['avg_residual_best_KB']:.2f} | {d['avg_finger_KB']:.2f} | {d['avg_resolve_KB']:.2f} | {d['avg_verify_KB']:.3f} | "
              f"{d['avg_pairs_true']:.1f} | {d['avg_suspects']:.1f} | {d['avg_secs']:.0f} |")
    else:
        print(f"| {case} | {mat} | {dec} | {d['smf']} | {d['verify']} | {d['commit_first'] if d['commit_first'] >= 0 else '-'} | {d['ratio']:.1f} | {ok} | {d['silent_errors']} | "
              f"- | fail | - | - | - | - | - | - | - | - | {d['avg_secs']:.0f} |")
