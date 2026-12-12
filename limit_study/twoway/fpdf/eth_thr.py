"""eth_thr.py -- density-evolution thresholds of the message-1 mixes at the Ethereum shape.

Paper, Table 1 (newest snapshot vs the one a day older): |A| = 292,222,740, |B| = 291,992,904,
|A \\ B| = 570,128, |B \\ A| = 340,292. The shape (difference / set size) does not depend on the scale,
so the classes are written for the full sizes.

  python eth_thr.py <first> <c> [mix-name ...]
    first = small : the party with the smaller set (fewer unique elements) sends message 1
            large : the other way round
Runs de_mix.py thr for each mix in parallel and prints its last line.
"""
import math, subprocess, sys, os

MIX = {
    'KS': '2:0.1022,3:0.3345,5:0.2211,6:0.0878,8:0.0647,12:0.0470,16:0.0297,20:0.0550,30:0.0579',
    'S8': '2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116',
    'KA': '2:0.0989,3:0.4343,5:0.1188,6:0.1183,8:0.0392,12:0.0854,16:0.0342,20:0.0065,30:0.0606,50:0.0037,100:0.0002',
}
COMMON = 291652612
U_NEW, U_OLD = 570128, 340292      # unique to the newest / to the older snapshot


def classes(first, c):
    a, b = (U_OLD, U_NEW) if first == 'small' else (U_NEW, U_OLD)   # a: unique to the sender of message 1
    NA, NB = COMMON + a, COMMON + b
    M = c * NA
    occ = M * (1 - math.exp(-NB / M))          # values where Bob holds something ("down" variables)
    return a, b, '%d:%d,%d:%d' % (round(occ), b, round(M), a)


def main():
    first, c = sys.argv[1], float(sys.argv[2])
    names = sys.argv[3:] or list(MIX)
    a, b, cl = classes(first, c)
    print('first=%s c=%g  a=%d b=%d  classes=%s' % (first, c, a, b, cl), flush=True)
    here = os.path.dirname(os.path.abspath(__file__))
    procs = [(nm, subprocess.Popen([sys.executable, os.path.join(here, 'de_mix.py'), 'thr', MIX.get(nm, nm), 'classes=' + cl],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)) for nm in names]
    for nm, p in procs:
        out = p.communicate()[0].strip().splitlines()
        print(nm, '|', out[-1] if out else '(no output)', flush=True)


if __name__ == '__main__':
    main()
