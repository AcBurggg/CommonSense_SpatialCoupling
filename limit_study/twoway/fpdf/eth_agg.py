"""eth_agg.py -- totals of a real-key run.

  python eth_agg.py <partsdir> <outdir>           a run in progress or just finished: <partsdir> holds
                                                  summary.txt (the sizes of the parts), <outdir> holds one
                                                  part_NNN.json per finished part
  python eth_agg.py merge <outdir> <file.jsonl>   writes the parts of <outdir> into one file, a line per part
  python eth_agg.py <sizes file> <file.jsonl>     the same totals from such a file. The stored run is read
                                                  this way:  python eth_agg.py runs/eth_real_parts.txt runs/eth_real.jsonl

Adds up the parts (each part is one fpdf trial), compares with the limit of the WHOLE instance (eq. (6) of
the paper for the total sizes) and, for the paper's one-day pair, with its Table 2. 1 KB = 8000 bits,
1 MB = 1000 KB (the paper's convention). Works on a partial run (reports how many parts are done).
"""
import glob, io, json, math, os, sys
sys.stdout.reconfigure(encoding="utf-8")


def lchoose2(n, k):
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) / math.log(2)


def read_parts(out):
    """part number -> the result line of that part (text), from a folder of part_NNN.json or from a merged file"""
    raw = {}
    if os.path.isdir(out):
        for fn in glob.glob(os.path.join(out, 'part_*.json')):
            txt = io.open(fn, encoding='utf-8').read().strip()
            if txt:
                raw[int(os.path.basename(fn)[5:8])] = txt.splitlines()[-1]
    else:
        for line in io.open(out, encoding='utf-8'):
            if line.strip():
                raw[int(json.loads(line)['part'])] = line.strip()
    return raw


def main():
    if sys.argv[1] == 'merge':
        raw = read_parts(sys.argv[2])
        with io.open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as g:
            for p in sorted(raw):
                g.write('{"part":%d,' % p + raw[p][1:] + '\n')      # the part's own line, with its number in front
        print('%d parts written to %s' % (len(raw), sys.argv[3]))
        return
    parts, out = sys.argv[1], sys.argv[2]
    sizes = {}
    for line in io.open(parts if os.path.isfile(parts) else os.path.join(parts, 'summary.txt'), encoding='utf-8'):
        f = line.split()
        if f and not line.startswith('#'):
            sizes[int(f[0])] = tuple(int(x) for x in f[1:4])
    N = sum(v[0] for v in sizes.values()); A = sum(v[1] for v in sizes.values()); B = sum(v[2] for v in sizes.values())
    res = {p: json.loads(t) for p, t in read_parts(out).items()}
    done = sorted(res)
    kb = sum(r['avg_KB'] for r in res.values())
    lb_parts = sum(r['lb_KB'] for r in res.values())
    ok = sum(r['ok'] for r in res.values())
    msgs = {}
    for r in res.values():
        m = int(round(r['avg_msgs']))
        msgs[m] = msgs.get(m, 0) + 1
    top = sum(r.get('top1', 0) for r in res.values())
    secs = sum(r.get('secs', 0) for r in res.values())
    lb = (lchoose2(N + A, A) + lchoose2(N + B, B)) / 8000.0
    print('instance: common %d, Alice only %d, Bob only %d  (|Alice| %d, |Bob| %d), %d parts' % (N, A, B, N + A, N + B, len(sizes)))
    print('parts done: %d of %d, exact %d, flagged %s' % (len(done), len(sizes), ok,
          [p for p in done if not res[p]['ok']] or 'none'))
    print('messages per part: %s   (the whole exchange takes the largest: %s)' % (dict(sorted(msgs.items())), max(msgs) if msgs else '-'))
    print('top-ups: %d   CPU time of the parts: %.1f h' % (top, secs / 3600))
    if any(r.get('repair') for r in res.values()):      # runs with the repair pass (fpdf option repair=1)
        print('repair pass: second finder in %d parts (%d mismatched fingerprints); fingerprints settled from scratch: %d suspects, %d located'
              % (sum(r.get('repaired', 0) for r in res.values()), round(sum(r.get('mism2', 0) for r in res.values())),
                 round(sum(r.get('susp', 0) for r in res.values())), round(sum(r.get('found', 0) for r in res.values()))))
    if len(done) == len(sizes) and done:
        print('cost: %.1f KB = %.4f MB = %.3f x the limit of the whole instance (%.4f MB); sum of the parts\' limits %.4f MB'
              % (kb, kb / 1000, kb / lb, lb / 1000, lb_parts / 1000))
        if abs(A - 340292) < 50 and abs(B - 570128) < 50 or abs(A - 570128) < 50 and abs(B - 340292) < 50:
            print('paper, Table 2 (same pair): CommonSense 5.866 MB (%.2f x), 5 rounds; IBLT 48.59 MB (%.1f x)'
                  % (5866 / lb, 48590 / lb))
        if abs(A - 5636348) < 50 and abs(B - 16885834) < 50:      # the fifty-day pair
            print('paper, Table 2 (same pair): CommonSense 118.1 MB (%.2f x), 5 rounds; IBLT 1192 MB (%.1f x)'
                  % (118100 / lb, 1192000 / lb))
    elif done:
        frac = sum(sum(sizes[p]) for p in done) / float(N + A + B)
        print('so far: %.3f MB for %.1f %% of the elements (%.3f x the limit of those parts)' % (kb / 1000, 100 * frac, kb / lb_parts))


if __name__ == '__main__':
    main()
