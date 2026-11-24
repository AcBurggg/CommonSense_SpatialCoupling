# report.py: tables for NOTES.md from results.jsonl (+ field-for-field check against combined_bt/results.jsonl)
# usage: python3 report.py
import json, os, collections
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
rows = [json.loads(l) for l in open(os.path.join(D, "results.jsonl")) if l.strip()]
cbt = [json.loads(l) for l in open(os.path.join(D, "..", "..", "combined_bt", "runs", "results.jsonl")) if l.strip()]

def brk(d):
    first = d["plane0_KB"] + d["plane1_KB"] + d["plane2_KB"]
    tot = d["avg_total_best_KB"]
    r1 = d["avg_r1_KB"]
    ver = d["avg_verify_KB"]
    later = d["avg_rest_KB"] - ver
    return first, r1, later, ver, tot

print("## per run (KB per successful run)")
print("| tag | seed | ok | silent | detected | rounds | KB | first | r1 | later resid. | verification | suspects | SW NACKs |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for d in rows:
    if d["success"] == 0:
        print("| %s | %d | 0/%d | %d | %d | - | - | - | - | - | - | - | - |" % (d["tag"], d["seed"], d["trials"], d["silent_errors"], d["detected_failures"]))
        continue
    f, r1, la, ve, t = brk(d)
    print("| %s | %d | %d/%d | %d | %d | %.2f | %.3f | %.3f | %.3f | %.3f | %.3f | %.1f | %.2f |" % (
        d["tag"], d["seed"], d["success"], d["trials"], d["silent_errors"], d["detected_failures"], d["avg_rounds"],
        t, f, r1, la, ve, d["avg_suspects"], d["avg_sw_increments"]))

print("\n## means over seeds")
g = collections.OrderedDict()
for d in rows: g.setdefault(d["tag"], []).append(d)
print("| tag | seeds | ok | silent | det | rounds | KB (per seed) | KB mean | first | r1 | later | verif |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|")
for t, ds in g.items():
    okd = [d for d in ds if d["success"] > 0]
    ok = sum(d["success"] for d in ds); n = sum(d["trials"] for d in ds)
    sil = sum(d["silent_errors"] for d in ds); det = sum(d["detected_failures"] for d in ds)
    if not okd:
        print("| %s | %s | %d/%d | %d | %d | - | - | - | - | - | - | - |" % (t, "/".join(str(d["seed"]) for d in ds), ok, n, sil, det)); continue
    m = lambda f: sum(f(d) for d in okd) / len(okd)
    print("| %s | %s | %d/%d | %d | %d | %.2f | %s | %.3f | %.3f | %.3f | %.3f | %.3f |" % (
        t, "/".join(str(d["seed"]) for d in ds), ok, n, sil, det, m(lambda d: d["avg_rounds"]),
        " / ".join("%.3f" % d["avg_total_best_KB"] for d in ds), m(lambda d: brk(d)[4]),
        m(lambda d: brk(d)[0]), m(lambda d: brk(d)[1]), m(lambda d: brk(d)[2]), m(lambda d: brk(d)[3])))

print("\n## reproduction: firstmsg binary (new flags off) vs combined_bt's own results.jsonl rows")
pairs = [("sym_cbt_k5_r5.0", "sym_btp"), ("asym_cbt_k5_r4.5", "asym_btp")]
skip = {"tag", "bin", "args", "avg_secs"}
for mine, theirs in pairs:
    for d in rows:
        if d["tag"] != mine: continue
        ref = [c for c in cbt if c["tag"] == theirs and c["seed"] == d["seed"]]
        if not ref: print(mine, d["seed"], "no reference row"); continue
        c = ref[-1]
        diff = [k for k in c if k not in skip and c[k] != d.get(k, "<missing>")]
        print("%s seed %d vs combined_bt %s: %d keys compared, %s" % (mine, d["seed"], theirs, len([k for k in c if k not in skip]),
              "IDENTICAL" if not diff else "DIFF " + str(diff[:8])))
