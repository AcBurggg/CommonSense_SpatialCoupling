#!/usr/bin/env python3
# one line per jsonl row: tag, ok/trials, silent, detected, KB (flattering), x LB, messages (incl. Alice's first),
# per-message breakdown, honest KB / msgs when present
import json, sys
for fn in sys.argv[1:]:
    for line in open(fn):
        line = line.strip()
        if not line: continue
        d = json.loads(line)
        kb = d.get("avg_total_best_KB", 0)
        lb = d.get("lower_bound_KB", 1)
        tr = d["trials"]; ok = d["success"]
        s = f'{d.get("tag","?"):34s} ok {ok}/{tr} sil {d["silent_errors"]} det {d.get("detected_failures",0)}  KB {kb:.3f} ({kb/lb:.2f}xLB)'
        if d.get("df") or d.get("hyb"):
            s += f' msgs {d.get("df_msgs",0):.2f} hist{d.get("df_msgs_hist")}'
            s += f' | first {d.get("b_first_KB",0):.3f} m2 {d.get("df_m2_KB",0):.3f} m3 {d.get("df_m3_KB",0):.3f} later {d.get("df_later_KB",0):.3f} ver {d.get("df_ver_KB",0):.3f} hash {d.get("b_hash_KB",0):.3f}'
            s += f' | l2 {d.get("avg_l2",0):.0f} miss {d.get("avg_mtrue",0):.0f}({d.get("avg_mhat",0):.0f}) fp {d.get("avg_ftrue",0):.0f}({d.get("avg_fhat",0):.0f}) A2 {d.get("avg_a2_tp",0):.0f}/{d.get("avg_a2_fp",0):.0f}/{d.get("avg_a2_miss",0):.0f} susp {d.get("avg_df_susp",0):.1f} pq {d.get("avg_pq",0):.1f}/{d.get("avg_pq_yes",0):.1f} stall {d.get("df_stall",0)} sw2f {d.get("df_sw2_fail",0)} swmsg {d.get("avg_sw_msgs",0):.2f} resmsg {d.get("avg_df_resid_msgs",0):.2f} fresh {d.get("avg_fresh_blocks",0):.2f}/{d.get("fresh_KB",0):.3f}'
            if d.get("df_hgf"): s += f' hgf {d.get("hgf_ok",0):.2f}/{d.get("hgf_tries",0):.2f} list {d.get("hgf_list",0):.2f} nodes {d.get("hgf_nodes",0):.0f} hmsg {d.get("hgf_hash_msgs",0):.2f}'
            if d.get("hyb"): s += f' A1 tp/fp/miss {d.get("avg_a2_tp",0):.0f}/{d.get("avg_a2_fp",0):.0f}/{d.get("avg_a2_miss",0):.0f} B1 miss/fp {d.get("avg_mtrue",0):.0f}/{d.get("avg_ftrue",0):.0f}'
        else:
            s += f' rounds {d.get("avg_rounds",0):.2f} (+1 first msg)'
        if "h_KB" in d:
            s += f' || HONEST {d["h_KB"]:.3f} KB ({d["h_over_lb"]:.2f}xLB) msgs {d["h_msgs"]:.2f} ok {d["h_success"]}/{d["h_trials"]} sil {d["h_silent"]} gaveup {d["h_gaveup"]} retried {d["h_retried"]}'
        print(s)
