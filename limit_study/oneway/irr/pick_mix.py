"""pick_mix.py -- the mix of the one-way sketch for a given difference rate.

A *mix* says how many rows of the sketch an element takes: "2:0.20,3:0.35,..." means 20 % of the elements
take 2 rows, 35 % take 3 rows, and so on (the column weights of the matrix, as fractions of the elements).
Both sides must use the same mix, so it is computed from |A| and |B| alone, which both know.

The table mix_table.txt holds one designed mix per rate n/d = 101 * 1.2^k (n = |B|, d = number of
differences), plus n/d = 2; it is built by mk_table.py / tab_build.py with the design tool de_lp.py.
The rule for a rate between two table rates (see NOTES_TABLE.md, section 4):
  'interp'  interpolate the two neighbouring mixes, fraction by fraction, linearly in ln(n/d);
  'next'    take the mix of the next sparser table rate as it is (a mix keeps decoding when the differences
            get denser, never when they get sparser).
A rate denser than the first entry gets the first entry; a rate sparser than the last entry is refused.

  python pick_mix.py <n> <d> [rule]      n = size of the larger set, d = number of differences
                                         (d > n/2: the mix for n - d, see ones())
  from pick_mix import pick; mix_string = pick(n / d)

Pure python, no numpy, so the result is the same string on every machine.
"""
import sys, math, io, os

_T = None      # the table, read once: list of (n/d, mix string, k, design value), sorted by n/d


def table(path=None):
    """The rows of mix_table.txt as tuples (n/d, mix string, grid index k, design value), sorted by n/d
    (densest rate first). The design value is the cost / limit that density evolution gives the mix at
    unlimited size. Read once and cached; a given path is always read again."""
    global _T
    if _T is None or path:
        path = path or os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mix_table.txt')
        rows = []
        for line in io.open(path, encoding='utf-8'):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            k, nd, cost, mix = line.split()
            rows.append((float(nd), mix, int(k), float(cost)))
        rows.sort()
        _T = rows
    return _T


def parse(s):
    """A mix string "weight:fraction,..." as a dict {weight: fraction}, the fractions scaled to sum to 1."""
    out = {}
    for item in s.split(','):
        a, b = item.split(':'); out[int(a)] = float(b)
    tot = sum(out.values())
    return {i: v / tot for i, v in out.items()}


def fmt(f):
    """A mix dict as a string with 4 decimals that sum to exactly 1.0000: fractions that round to 0 are
    dropped, and the largest fraction takes up the rounding."""
    q = {i: int(round(v * 10000)) for i, v in f.items()}       # fractions in units of 1e-4
    q = {i: v for i, v in q.items() if v > 0}
    big = max(q, key=lambda i: q[i])
    q[big] += 10000 - sum(q.values())
    return ','.join('%d:%.4f' % (i, q[i] / 10000.0) for i in sorted(q))


def pick(nd, rule='interp', path=None):
    """The mix string for the rate nd = n/d, by rule 'interp' or 'next' (see the top of the file).
    ValueError if nd is sparser than the last table entry. The table stores n/d to four decimals, so a
    rate within a relative 1e-4 of a table rate counts as that rate."""
    T = table(path)
    if nd > T[-1][0] * 1.0001:
        raise ValueError('n/d = %.1f is sparser than the last table entry (%.1f)' % (nd, T[-1][0]))
    if nd <= T[0][0]:
        return T[0][1]
    j = 0
    while T[j][0] < nd / 1.0001:      # first entry at or above nd
        j += 1
    hi = T[j]                         # the sparser neighbour (or nd itself)
    if rule == 'next' or abs(math.log(hi[0] / nd)) < 1e-4:
        return hi[1]
    lo = T[j - 1]                     # the denser neighbour
    t = (math.log(nd) - math.log(lo[0])) / (math.log(hi[0]) - math.log(lo[0]))   # 0 at lo, 1 at hi
    a, b = parse(lo[1]), parse(hi[1])
    return fmt({i: (1 - t) * a.get(i, 0.0) + t * b.get(i, 0.0) for i in set(a) | set(b)})


def limit_bits(n, d):
    """log2 C(n, d) / d: the lower bound in bits per difference"""
    return (math.lgamma(n + 1) - math.lgamma(d + 1) - math.lgamma(n - d + 1)) / math.log(2) / d


def ones(n, d):
    """what Bob decodes among his n elements: the d differences, or, when more than half of his set is
    different, the n - d common elements (same sketch, he complements the syndrome with M 1_B)"""
    return min(d, n - d)


if __name__ == '__main__':
    n, d = float(sys.argv[1]), float(sys.argv[2])
    d = ones(n, d)
    rule = sys.argv[3] if len(sys.argv) > 3 else 'interp'
    print(pick(n / d, rule))
