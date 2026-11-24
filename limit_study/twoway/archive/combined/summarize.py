#!/usr/bin/env python3
"""Tables for NOTES.md from results.jsonl, sw_eval.jsonl and stress.jsonl (run with python3 -I)."""
import json, sys, os, collections

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")


def load(name):
    p = os.path.join(D, name)
    if not os.path.exists(p):
        return []
    return [json.loads(l) for l in open(p) if l.strip()]


def kb(r):
    return r.get("avg_total_best_KB", r.get("avg_total_KB"))


def main_table():
    rows = load("results.jsonl")
    by = collections.OrderedDict()
    for r in rows:
        by.setdefault(r["tag"], []).append(r)
    print("| tag | binary | seed | ok | silent | rounds | total KB | x LB | first | resid | check/verify | SW incs |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for tag, rs in by.items():
        for r in sorted(rs, key=lambda x: int(x.get("seed", 0))):
            chk = r.get("avg_check_KB", 0) or 0
            ver = r.get("avg_verify_KB", 0) or 0
            fing = (r.get("avg_finger_KB", 0) or 0) + (r.get("avg_resolve_KB", 0) or 0)
            print(f"| {tag} | {r['bin']} | {r.get('seed')} | {r['success']}/{r['trials']} | {r['silent_errors']} | "
                  f"{r['avg_rounds']:.2f} | {kb(r):.2f} | {r['total_best_over_lb']:.2f} | {r['avg_first_KB']:.2f} | "
                  f"{r['avg_residual_best_KB']:.2f} | {chk + ver + fing:.3f} | {r.get('avg_sw_increments', 0)} |")
    print()
    print("Seed averages (unweighted mean of the three seeds; every row had 8 trials):")
    print("| tag | ok | silent | rounds | total KB | x LB |")
    print("|---|---|---|---|---|---|")
    for tag, rs in by.items():
        n = len(rs)
        print(f"| {tag} | {sum(r['success'] for r in rs)}/{sum(r['trials'] for r in rs)} | "
              f"{sum(r['silent_errors'] for r in rs)} | {sum(r['avg_rounds'] for r in rs)/n:.2f} | "
              f"{sum(kb(r) for r in rs)/n:.2f} | {sum(r['total_best_over_lb'] for r in rs)/n:.2f} |")


def breakdown(tag):
    rows = [r for r in load("results.jsonl") if r["tag"] == tag]
    if not rows:
        return
    acc = collections.defaultdict(lambda: [0.0, 0.0, 0.0])  # res, ver, count
    first = [0.0, 0.0, 0.0]
    hashb = final = hdr = 0.0
    tot = 0.0
    for r in rows:
        for p in range(3):
            first[p] += r[f"plane{p}_KB"] / len(rows)
        hashb += r["avg_hash_KB"] / len(rows)
        final += r["avg_final_KB"] / len(rows)
        tot += kb(r) / len(rows)
        ok = r["success"]
        for m in r.get("per_msg", []):
            a = acc[m["r"]]
            # per_msg values are averages over the n successful trials that had the message;
            # convert to "per successful trial" by n / ok
            a[0] += m["res"] * m["n"] / ok / len(rows) / 8000
            a[1] += m["ver"] * m["n"] / ok / len(rows) / 8000
            a[2] += m["n"] / ok / len(rows)
    print(f"Per-message breakdown, {tag} (KB per successful trial, mean of {len(rows)} seeds):")
    print("| message | KB | share | note |")
    print("|---|---|---|---|")
    fk = sum(first)
    print(f"| first (SW: plane0 raw {first[0]:.2f} + plane1 {first[1]:.2f} + plane2 {first[2]:.2f}) | {fk:.2f} | {fk/tot:.0%} | incl. plane hashes, NACKs, increments |")
    for k in sorted(acc):
        if k >= 1000:
            continue
        a = acc[k]
        who = "B->A" if k % 2 == 1 else "A->B"
        print(f"| r{k} ({who}) residual | {a[0]:.3f} | {a[0]/tot:.0%} | present in {a[2]:.2f} of trials |")
        if a[1] > 0.0005:
            print(f"| r{k} ({who}) verification (suspect hashes / answers / overflow list) | {a[1]:.3f} | {a[1]/tot:.0%} | |")
    if 1001 in acc:
        a = acc[1001]
        print(f"| final message + end-game verification | {a[1]:.3f} | {a[1]/tot:.0%} | incl. 'residual zero' bit |")
    print(f"| set hashes h(A), h(D_A) | {hashb:.3f} | {hashb/tot:.0%} | |")
    print(f"| **total** | **{tot:.2f}** | | |")


def sw_table():
    rows = load("sw_eval.jsonl")
    if not rows:
        return
    by = collections.OrderedDict()
    for r in rows:
        a = r["args"]
        key = (r["dA"], " ".join(x for x in a.split() if x.startswith(("sw_alpha", "sw_inc", "sw_list", "sw_nodup"))))
        by.setdefault(key, []).append(r)
    print("SW first message on the 24 evaluation instances (seeds 7, 13, 424242 x 8 trials):")
    print("| case | SW setting | first KB | extra msgs (2/NACK) | NACKs plane1 | NACKs plane2 | hard SW failures |")
    print("|---|---|---|---|---|---|---|")
    for (dA, s), rs in by.items():
        n = len(rs)
        print(f"| {'sym' if dA == 1000 else 'asym'} | {s} | {sum(r['avg_first_KB'] for r in rs)/n:.3f} | "
              f"{sum(r['avg_rounds'] for r in rs)/n:.2f} | {sum(r['sw_inc_plane1'] for r in rs)/n:.3f} | "
              f"{sum(r['sw_inc_plane2'] for r in rs)/n:.3f} | {sum(r['sw_fail'] for r in rs)} |")


def stress_table():
    rows = load("stress.jsonl")
    if not rows:
        return
    print("| tag | q | seed | ok | silent | rounds | KB | suspects | pairs found | missed | missed (naive mod-q) | pairs left | overflow rows | max S_A |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['tag']} | {r['modq']} | {r['seed']} | {r['success']}/{r['trials']} | {r['silent_errors']} | "
              f"{r['avg_rounds']:.2f} | {kb(r):.2f} | {r['avg_suspects']:.1f} | {r['avg_pairs_found']:.2f} | "
              f"{r['missed_total']:.0f} | {r['missed_naive_total']:.0f} | {r['pairs_left_total']:.0f} | "
              f"{r['ovf_rows_total']:.0f} | {r['max_SA']} |")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "main"):
        main_table(); print()
    if what in ("all", "breakdown"):
        breakdown("sym_comb_bytes"); print(); breakdown("asym_comb_bytes"); print()
    if what in ("all", "sw"):
        sw_table(); print()
    if what in ("all", "stress"):
        stress_table()
