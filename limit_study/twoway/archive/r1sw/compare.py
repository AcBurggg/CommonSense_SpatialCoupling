#!/usr/bin/env python3
# compare.py A.jsonl B.jsonl: line-by-line, every key of A (combined_bt) must exist in B (r1sw) with
# the same value (except timing / tag / bin). Prints B's extra keys once.
import json, sys
a = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
b = [json.loads(l) for l in open(sys.argv[2]) if l.strip()]
assert len(a) == len(b), (len(a), len(b))
ok = True
for i, (x, y) in enumerate(zip(a, b)):
    diff = [k for k in x if k not in ('avg_secs', 'bin', 'tag') and x[k] != y.get(k, '<missing>')]
    print(f"config {i} ({x.get('tag')}): {len(x)} keys compared, {'IDENTICAL' if not diff else 'DIFF ' + str([(k, x[k], y.get(k)) for k in diff])}")
    ok &= not diff
    if i == 0: print("  keys only in r1sw:", [k for k in y if k not in x])
print("ALL IDENTICAL" if ok else "MISMATCH")
