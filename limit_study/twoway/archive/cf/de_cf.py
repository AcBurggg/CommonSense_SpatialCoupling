"""de_cf.py -- density evolution / LP design of column-weight mixes for the CF coarse planes.

Same machinery as ../../../oneway/irr/de_lp.py (imported read-only), but the "channel" is a MIXTURE of
binary symmetric channels: a plane of the coarse Slepian-Wolf code has heterogeneous priors (e.g. plane 1
at level 1: 16.5% of the buckets are odd and their bit is ~uniform, the rest are BSC(0.0098)).
A mixture of symmetric densities is symmetric, so DE, symmetrisation and the LP are unchanged.

Rate unit: rho = rows / (n_var * H), H = sum_i w_i h(p_i) (rows per bit of entropy). Rows Poisson with
mean c = kbar * n_var / rows = kbar / (rho * H).

Usage:
  python de_cf.py thr "<mix>" ch="w1:p1,w2:p2,..."          threshold rho of a node mix
  python de_cf.py opt "<degree list>" start="<mix>" ch=...   LP improvement (fixed c per step)
  python de_cf.py skel la=0.1 lb=0.1                         prints the plane channels of Skellam(la,lb)
"""
import sys, math, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'oneway', 'irr'))
import numpy as np
import de_lp as D


def hb(p):
    if p <= 0 or p >= 1: return 0.0
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)


def parse_ch(s):
    out = []
    for it in s.split(','):
        w, p = it.split(':'); out.append((float(w), float(p)))
    tot = sum(w for w, _ in out)
    return [(w / tot, p) for w, p in out]


def channel_mix(ch):
    a = np.zeros(D.Q)
    for w, p in ch:
        p = min(max(p, 1e-12), 0.5)
        a += w * D.channel(p) if p < 0.5 else w * _half()
    return a


def _half():
    z = np.zeros(D.Q); z[D.M] = 1.0; return z


def ent(ch):
    return sum(w * hb(p) for w, p in ch)


def bhat(ch):
    return sum(w * 2 * math.sqrt(p * (1 - p)) for w, p in ch)


def de_run(lam, c, ch, iters=3000, target=1e-9, record=False, stall=1e-7):
    chd = channel_mix(ch)
    degs = sorted(lam)
    a = chd.copy()
    traj = []
    e_prev = D.perr(a)
    nstall = 0
    for t in range(iters):
        b = D.symmetrize(D.check_update(a, c))
        pws = D.conv_powers(b, degs)
        comps = {i: D.symmetrize(D.sat_conv(chd, pws[i])) for i in degs}
        if record:
            traj.append((e_prev, {i: D.perr(comps[i]) for i in degs}))
        a = sum(lam[i] * comps[i] for i in degs)
        e = D.perr(a)
        if e < target:
            return True, t + 1, traj
        if e > e_prev * (1 - stall):
            nstall += 1
            if nstall >= 5:
                return False, t + 1, traj
        else:
            nstall = 0
        e_prev = min(e, e_prev)
    return False, iters, traj


def threshold(f, ch, lo=1.0, hi=2.0, tol=0.005, iters=4000):
    lam, kb = D.node_to_edge(f)
    H = ent(ch)
    def ok(r):
        return de_run(lam, kb / (r * H), ch, iters=iters)[0]
    if not ok(hi):
        return None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if ok(mid): hi = mid
        else: lo = mid
    return hi


def lp_step(lam, degs, c, ch, mu=0.002, trust=0.03, iters=4000):
    cur = {i: lam.get(i, 0.0) for i in degs}
    okc, nit, traj = de_run(cur, c, ch, iters=iters, record=True)
    if not okc:
        return None, nit
    x0 = np.array([cur[i] for i in degs]); n = len(degs)
    lo = np.maximum(x0 - trust, 0.0); hi = np.minimum(x0 + trust, 1.0)
    rows = []; rhs = []
    idx = list(range(len(traj)))
    if len(idx) > 400:
        idx = sorted(set(np.linspace(0, len(traj) - 1, 400).astype(int).tolist()))
    for t in idx:
        e_t, ei = traj[t]
        if e_t < 1e-8: continue
        rows.append([ei[i] for i in degs]); rhs.append((1 - mu) * e_t)
    if 2 in degs:
        r_ = [0.0] * n; r_[degs.index(2)] = c * bhat(ch); rows.append(r_); rhs.append(0.98)
    A = np.array(rows); bvec = np.array(rhs)
    A = np.vstack([A, np.ones(n), -np.ones(n)]); bvec = np.concatenate([bvec, [1.0], [-1.0]])
    b2 = bvec - A @ lo
    A2 = np.vstack([A, np.eye(n)]); b2 = np.concatenate([b2, hi - lo])
    u0 = x0 - lo
    slack = b2 - A2 @ u0
    b2 = np.where(slack < 0, A2 @ u0 + 1e-12, b2)
    A3 = np.hstack([A2, -A2]); b3 = np.maximum(b2 - A2 @ u0, 0.0)
    obj = np.array([1.0 / i for i in degs]); c3 = np.concatenate([obj, -obj])
    w = D.simplex(c3, A3, b3)
    x = np.maximum(x0 + w[:n] - w[n:], 0.0); x /= x.sum()
    return {i: float(x[k]) for k, i in enumerate(degs)}, nit


def skellam_planes(la, lb, K=12):
    """per-plane channel mixtures for delta ~ Skellam(la, lb) (receiver knows delta mod 2^p)"""
    from math import exp, factorial
    pa = [exp(-la) * la ** k / factorial(k) for k in range(K + 1)]
    pb = [exp(-lb) * lb ** k / factorial(k) for k in range(K + 1)]
    pd = {}
    for i in range(K + 1):
        for j in range(K + 1):
            pd[i - j] = pd.get(i - j, 0) + pa[i] * pb[j]
    out = []
    for p in range(3):
        m = 1 << p
        comps = {}
        for r in range(m):
            cls = {d: v for d, v in pd.items() if d % m == r}
            tot = sum(cls.values())
            p1 = sum(v for d, v in cls.items() if (d % (2 * m)) >= m) / tot
            comps[r] = (tot, min(p1, 1 - p1))
        out.append(comps)
    return out, pd


def main():
    mode = sys.argv[1]
    kv = dict(a.split('=', 1) for a in sys.argv[2:] if '=' in a)
    if mode == 'skel':
        la = float(kv.get('la', 0.1)); lb = float(kv.get('lb', 0.1))
        planes, pd = skellam_planes(la, lb)
        Hd = -sum(v * math.log2(v) for v in pd.values() if v > 0)
        print('H(delta) = %.5f bits/bucket' % Hd)
        for p, comps in enumerate(planes):
            ch = [(w, q) for w, q in comps.values()]
            print('plane %d: ch="%s"  H=%.5f' % (p, ','.join('%.6g:%.6g' % (w, q) for w, q in ch), ent(ch)))
        return
    ch = parse_ch(kv['ch'])
    if mode == 'thr':
        f = D.parse_mix(sys.argv[2])
        t0 = time.time()
        r = threshold(f, ch, lo=float(kv.get('lo', 1.0)), hi=float(kv.get('hi', 2.0)), tol=float(kv.get('tol', 0.005)))
        print('mix %s kbar %.3f  H %.5f  DE threshold rho = %s  %.0fs' % (D.fmt(f), sum(i * v for i, v in f.items()), ent(ch), r, time.time() - t0), flush=True)
    elif mode == 'opt':
        degs = [int(x) for x in sys.argv[2].split(',')]
        f = D.parse_mix(kv['start'])
        lam, kb = D.node_to_edge(f)
        lam = {i: lam.get(i, 0.0) for i in degs}
        H = ent(ch)
        r = float(kv.get('r', 0)) or threshold(f, ch, lo=float(kv.get('lo', 1.0)), hi=float(kv.get('hi', 2.0)), tol=0.01) * 1.003
        iters = int(kv.get('iters', 30)); trust = float(kv.get('trust', 0.03)); mu = float(kv.get('mu', 0.002))
        best = (r, dict(lam))
        print('start rho=%.4f %s' % (r, D.fmt(D.edge_to_node({i: v for i, v in lam.items() if v > 0})[0])), flush=True)
        for it in range(iters):
            fcur, kb = D.edge_to_node({i: v for i, v in lam.items() if v > 0})
            c = kb / (r * H)
            new, nit = lp_step(lam, degs, c, ch, mu=mu, trust=trust)
            if new is None:
                r *= 1.004; lam = dict(best[1]); trust *= 0.7
                print('it %d: not decodable, back off to rho=%.4f' % (it, r), flush=True)
                continue
            fn, kbn = D.edge_to_node({i: v for i, v in new.items() if v > 1e-9})
            rn = kbn / (c * H)
            lam_n = {i: new.get(i, 0.0) for i in degs}
            okn = de_run(lam_n, c, ch, iters=4000)[0]
            print('it %d: rho %.4f -> %.4f %s kbar %.3f %s' % (it, r, rn, 'ok ' if okn else 'FAIL', kbn, D.fmt(fn)), flush=True)
            if okn and rn < r - 1e-6:
                lam, r = lam_n, rn; best = (r, dict(lam))
            else:
                trust *= 0.6; mu *= 1.5
                if trust < 1e-3: break
        fb, kbb = D.edge_to_node({i: v for i, v in best[1].items() if v > 1e-9})
        print('BEST rho=%.4f kbar=%.3f mix %s' % (best[0], kbb, D.fmt(fb)), flush=True)


if __name__ == '__main__':
    main()
