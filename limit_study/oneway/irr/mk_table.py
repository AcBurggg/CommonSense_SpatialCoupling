"""mk_table.py -- one-way column-weight mixes on a grid of difference rates n/d, designed as chains.

A mix designed for one n/d stays decodable (at a small loss) for denser differences, and breaks for sparser
ones. So a chain walks from sparse to dense: each rate starts from the design of the rate before it, at the
same number of rows per difference when that still decodes (this keeps the row density, differences per row,
along the chain), and is then improved by the LP of de_lp.py.

  python mk_table.py name=<chain> nds=900.5,750.4,... seed="<mix>" [thick=300:0.005] [stab=0.98] [iters=30]
                     [iters0=..]  (LP steps for the first rate)   [up=1 seed_nd=1001 grow=1.055 heavy=200]

up=1 walks the other way (towards sparser differences); each start mix is then adapted by transfer_up.

Appends one JSON line per rate to tab_<chain>.jsonl; progress in tab_<chain>.log.
"""
import sys, math, time, json, io
import de_lp
from de_lp import parse_mix, node_to_edge, edge_to_node, de_run, lp_step, threshold, fmt

DEGS = [2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 25, 30, 40, 50, 70, 100, 150, 200, 300]


def LB(nd):
    return (math.lgamma(nd * 1e6 + 1) - math.lgamma(1e6 + 1) - math.lgamma(nd * 1e6 - 1e6 + 1)) / math.log(2) / 1e6


def decodes(f, r, nd):
    lam, kb = node_to_edge(f)
    return de_run(lam, kb * nd / r, 1.0 / nd, iters=4000)[0]


def design(f, r, nd, log, iters=30, trust=0.03, mu=0.002):
    """LP improvement of node mix f, decodable at r rows per difference, at rate nd. Returns (r, mix)."""
    p = 1.0 / nd
    lam, kb = node_to_edge(f)
    degs = sorted(set(DEGS) | set(lam))
    lam = {i: lam.get(i, 0.0) for i in degs}
    best = (r, dict(lam))
    small = 0      # consecutive LP steps that gained less than 0.01 %: three of them end the run
    endgame = False   # failed steps count towards that only once a step has gained little: at the start of a
    #                   run a few steps often fail until the trust region has shrunk (2026-11-19: counting those
    #                   ended four redesign runs before they had moved)
    for it in range(iters):
        fcur, kb = edge_to_node({i: v for i, v in lam.items() if v > 0})
        c = kb / (r * p)
        try:
            new, nit = lp_step(lam, degs, c, p, mu=mu, trust=trust)
        except RuntimeError as e:
            log('  it %d: LP failed (%s), smaller step' % (it, e))
            trust *= 0.6; mu *= 1.5
            if trust < 1e-3: break
            continue
        if new is None:
            r *= 1.004; lam = dict(best[1]); trust *= 0.7
            log('  it %d: not decodable, back off to r=%.4f' % (it, r))
            if trust < 1e-3: break
            continue
        fn, kbn = edge_to_node({i: v for i, v in new.items() if v > 1e-9})
        rn = kbn / (c * p)
        lam_n = {i: new.get(i, 0.0) for i in degs}
        okn = de_run(lam_n, c, p, iters=4000)[0]
        log('  it %d: r %.4f -> %.4f %s kbar %.3f (DE %d) %s' % (it, r, rn, 'ok' if okn else 'FAIL', kbn, nit, fmt(fn)))
        if okn and rn < r - 1e-6:
            endgame = (r - rn) < 1e-4 * r
            small = small + 1 if endgame else 0
            lam, r = lam_n, rn
            best = (r, dict(lam))
        else:
            if endgame: small += 1
            trust *= 0.6; mu *= 1.5
            if trust < 1e-3: break
        if small >= 3: break
    fb, kbb = edge_to_node({i: v for i, v in best[1].items() if v > 1e-9})
    return best[0], fb


def transfer_up(f, nd_from, nd_to, grow, heavy):
    """carry a mix to a sparser rate: the stability limit of the weight-2 columns falls like sqrt(d/n), so their
    share is cut by that factor (the rest goes to weight 3); and the limit needs more rows per difference, so the
    average weight is raised by the factor grow (mass added at weight heavy) to keep the differences per row."""
    f = dict(f)
    if 2 in f:
        # at equal differences per row the limit on the weight-2 share is proportional to sqrt(p / (1 - p)), p = d/n
        # (for sparse differences that is sqrt(d/n); near p = 1/2 the 1 - p matters)
        pf, pt = 1.0 / nd_from, 1.0 / nd_to
        new2 = f[2] * math.sqrt((pt / (1 - pt)) / (pf / (1 - pf))) * 0.99
        f[3] = f.get(3, 0.0) + f[2] - new2
        f[2] = new2
    kb = sum(i * v for i, v in f.items())
    eps = (grow - 1.0) * kb / (heavy - kb)
    f = {i: v * (1 - eps) for i, v in f.items()}
    f[heavy] = f.get(heavy, 0.0) + eps
    return f


def main():
    kv = dict(a.split('=', 1) for a in sys.argv[1:] if '=' in a)
    name = kv['name']
    nds = [float(x) for x in kv['nds'].split(',')]
    de_lp.STAB = float(kv.get('stab', 0.98))
    iters = int(kv.get('iters', 30))
    f = parse_mix(kv['seed'])
    if 'thick' in kv:
        w, eps = kv['thick'].split(':'); w = int(w); eps = float(eps)
        f = {i: v * (1 - eps) for i, v in f.items()}; f[w] = f.get(w, 0.0) + eps
    lf = io.open('tab_%s.log' % name, 'a', encoding='utf-8')

    def log(s):
        lf.write(s + chr(10)); lf.flush()

    r_prev = float(kv.get('r0', 0)) or None
    up = int(kv.get('up', 0))            # 1: the chain walks towards sparser differences (see transfer_up)
    nd_prev = float(kv.get('seed_nd', 0)) or None
    iters0 = int(kv.get('iters0', iters))
    first = True
    for nd in nds:
        t0 = time.time()
        lb = LB(nd)
        if up and nd_prev is not None and nd > nd_prev:
            f = transfer_up(f, nd_prev, nd, float(kv.get('grow', 1.055)), int(kv.get('heavy', 200)))
            r_prev = None
        how = 'same rows'
        if r_prev is not None and r_prev < lb * 1.25 and decodes(f, r_prev, nd):
            r = r_prev
        else:
            how = 'threshold'
            r = threshold(f, nd, lo=lb * 1.001, hi=lb * 1.6, tol=0.02)
            if r is None:
                r = threshold(f, nd, lo=lb * 1.6, hi=lb * 3.0, tol=0.05)
            if r is None:
                log('nd %.3f: start mix does not decode, chain stops' % nd); break
            r *= 1.003
        kb0 = sum(i * v for i, v in f.items())
        log('nd %.3f LB %.4f: start r=%.4f (%.4f x, %s) kbar %.3f delta %.3f  %s' % (nd, lb, r, r / lb, how, kb0, kb0 / r, fmt(f)))
        r1, f1 = design(f, r, nd, log, iters=iters0 if first else iters)
        first = False
        # round to the 4 decimals that are written down, then measure the rounded mix
        fr = parse_mix(fmt(f1))
        rt = threshold(fr, nd, lo=r1 * 0.998, hi=r1 * 1.004, tol=0.0006 * r1)
        if rt is None:
            rt = threshold(fr, nd, lo=r1 * 1.004, hi=r1 * 1.03, tol=0.0006 * r1)
        if rt is None:
            rt = threshold(fr, nd, lo=r1, hi=lb * 1.6, tol=0.003)
        kb = sum(i * v for i, v in fr.items())
        rec = {'chain': name, 'nd': nd, 'LB': round(lb, 5), 'r_lp': round(r1, 5), 'r': round(rt, 5) if rt else None,
               'cost': round(rt / lb, 5) if rt else None, 'kbar': round(kb, 4), 'delta': round(kb / (rt or r1), 4),
               'mix': fmt(fr), 'secs': round(time.time() - t0)}
        with io.open('tab_%s.jsonl' % name, 'a', encoding='utf-8') as g:
            g.write(json.dumps(rec) + chr(10))
        log('nd %.3f DONE r=%.4f cost %.4f kbar %.3f delta %.3f %s  (%.0fs)' % (nd, rt or -1, (rt or 0) / lb, kb, rec['delta'], fmt(fr), time.time() - t0))
        f = fr
        r_prev = (rt or r1) * 1.002
        nd_prev = nd
    log('CHAIN_DONE')


if __name__ == '__main__':
    main()
