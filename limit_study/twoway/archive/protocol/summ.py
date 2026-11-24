#!/usr/bin/env python3
"""Pretty-print sim JSON lines (stdin or files); non-JSON lines are echoed."""
import json, sys

def rows(stream):
    for l in stream:
        l = l.strip()
        if not l:
            continue
        try:
            d = json.loads(l)
        except Exception:
            print(l)
            continue
        tag = d.get('proto', 'pingpong')
        tag = (tag + '/' + d['decoder']) if tag == 'pingpong' else tag
        print(f"{tag:14s} {d['matrix']:7s} n={d['n_common']} dA={d['dA']} dB={d['dB']} r={d['ratio']:.2f} "
              f"ok={d['success']}/{d['trials']} sil={d['silent_errors']} rnd={d['avg_rounds']:.2f} "
              f"tot={d['avg_total_best_KB']:.2f}KB x{d['total_best_over_lb']:.3f} | first={d['avg_first_KB']:.2f} "
              f"later={d['avg_residual_best_KB']:.2f} fing={d['avg_finger_KB']:.2f} resv={d['avg_resolve_KB']:.2f} "
              f"| LB={d['lower_bound_KB']:.2f} {d['avg_secs']:.1f}s "
              f"ow={d.get('ow_ratio','-')}/{d.get('ow_k','-')}/{d.get('ow_matrix','-')} rest={d.get('rest_ratio','-')} tau={d.get('tau','-')}")

if len(sys.argv) > 1:
    for f in sys.argv[1:]:
        with open(f) as fh:
            rows(fh)
else:
    rows(sys.stdin)
