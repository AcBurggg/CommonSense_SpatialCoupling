"""de_mix.py -- oneway/irr/de_lp.py with prior classes: variables that start with different beliefs.
Used to design the mix of message 1 of the two-way protocol FP-DF (twoway/fpdf/NOTES.md, "Code design for
message 1"), where the fingerprints fall into kinds with very different chances of being ones.

What differs from de_lp.py. The option classes=count:flips,count:flips,... describes the kinds: each class has
count variables, of which flips are expected to be ones, so its prior is p_j = flips / count. With it
  - the starting LLR density is the mixture of the classes' two-point densities (channel, channel1);
  - the stability condition uses the average Bhattacharyya number of the classes (bhatt);
  - p and nd are the averages over all variables, and LB is the entropy sum_j count_j h2(p_j) / sum_j flips_j
    in bits per expected one (h2 = binary entropy), so r is rows per expected one.
Apart from the classes it differs from de_lp.py in three places, where de_lp.py is more careful:
  - check_update does not rescale the mass to 1. With c in the hundreds or more, round-off can then grow until
    a mix that decodes is reported as not decoding (NOTES_TABLE.md in oneway/irr, section 3), so thresholds can
    come out too high, never too low.
  - simplex is the plain tableau method (first column that improves, absolute pivot tolerance); with a small
    trust region it can return a poor step, which the DE check of the new mix then rejects.
  - lp_step does not check the LP result against the trust region.
threshold also searches a wider range of r by default (4 to 24). Everything else reads as in de_lp.py, so that
diff of the two files shows only these places. The rest of this text is that of de_lp.py and describes
the one-way setting; with classes, read "element" as "fingerprint" and p as the average prior.

The setting (REPORT.md, Part 1). Bob holds n elements; d of them are missing from Alice's set. Each element
takes some rows of the sketch by hashing, and how many it takes is drawn from the *mix*. Alice sends one parity
bit per row; Bob XORs in the parities of his own set and is left with, for each row, the parity of the missing
elements in it. He finds them by BP (belief propagation): elements are the variable nodes, rows are the check
nodes, and every element starts with the belief "missing with probability p = d/n". This is BP decoding of an
LDPC code: as if the all-zero word had been sent over a binary symmetric channel that flips each bit with
probability p. DE follows BP at unlimited size: it tracks the distribution of the message values instead of
the messages, and tells whether the share of wrong messages goes to zero.

Symbols used throughout
  p       d/n, the prior probability that an element is missing
  L0      ln((1-p)/p), the starting LLR (log-likelihood ratio) of every element. LLRs are taken from the point
          of view of the true value: positive means right, negative means wrong. So the starting LLR is +L0 with
          probability 1-p and -L0 with probability p.
  i       a column weight: the number of rows an element takes
  f       the node mix {i: share of the elements that take i rows}; this is what mix_table.txt stores
  lam     the edge mix {i: share of the (element, row) pairs that belong to elements of weight i},
          lam_i = i f_i / kbar. DE and the LP use lam because messages travel along edges.
  kbar    the average column weight, sum_i i f_i (edges per element)
  l       the number of rows
  r       l / d, rows per difference. One row is one bit, so r is the cost in bits per difference.
  c       the average number of elements in a row, kbar n / l = kbar / (r p). Elements pick rows uniformly, so a
          row holds a Poisson number of elements, and an edge sees Poisson(c) other edges in its row.
  LB      the limit log2 C(n, d) / d in bits per difference; r / LB is cost / limit

Density evolution (de_run). The state is one array a of Q numbers: the probability that the message an element
sends to a row has each LLR value on a grid from -LMAX to LMAX in steps of DL. One iteration has two steps:
  row side (check_update): a row tells an element what the parity says given the Poisson(c) other messages in
      that row (the tanh rule). With G = -ln tanh(|L|/2) the rule adds the G values and multiplies the signs, so
      the output density is a compound Poisson sum, computed with one FFT on a grid in G.
  element side (conv_powers, sat_conv): an element of weight i sends its starting LLR plus the messages from its
      i-1 other rows, so its outgoing density is the convolution of the channel density with i-1 copies of the
      row density, clipped at +-LMAX. The new a is the lam-weighted sum of these per-weight densities.
After every step the density is made symmetric (symmetrize), which removes round-off. The error probability
perr(a) is the mass on the wrong side. "Decodes" means it falls below 1e-9; "does not decode" means it stops
falling (5 iterations in a row without a relative drop of 1e-7) or the iteration limit is reached.
The threshold (threshold) is the smallest r at which DE decodes, found by bisection on r.

The LP (lp_step), the classic design step of Richardson, Shokrollahi and Urbanke. Keep c fixed and run DE for
the current lam, recording at every iteration t the error e_t going in and, for every weight i, the error e_t,i
of the message a weight-i element sends out. If the rows stay as they are, a new edge mix x makes the error at
step t about sum_i x_i e_t,i. The LP is
  maximise    sum_i x_i / i                        (this is 1 / kbar: fewer edges per element, and at the same c
                                                    fewer edges means fewer rows)
  subject to  sum_i x_i e_t,i <= (1 - mu) e_t      for the recorded steps t: every step still makes the error
                                                    smaller, with a margin mu
              x_2 * c * 2 sqrt(p (1 - p)) <= STAB  stability, see lp_step
              |x_i - lam_i| <= trust, 0 <= x_i <= 1  trust region: the linear prediction holds only near lam
              x_i <= CAPS[i]                       optional caps on single weights
              sum_i x_i = 1
The caller (main, mode opt) then runs DE on the new mix at the same c, and keeps it only if it decodes and
needs fewer rows. The LP is small and dense; it is solved by the simplex method written out below, so that the
tool needs nothing beyond numpy.

Usage:
  python de_mix.py thr  "2:0.171,3:0.091,5:0.548,6:0.031,20:0.032,30:0.126" [nd=101] [classes=96910:1000,1212000:1000]
  python de_mix.py opt  "2,3,4,5,6,8,10,12,16,20,30" start="2:0.2,3:0.13,5:0.5,30:0.17" [nd=101] [iters=40] [classes=...]
  thr   prints the threshold r of the node mix and r / LB. Options: nd = n/d, tol = bisection tolerance in r.
  opt   improves the node mix start over the listed weights; prints every LP step and the best mix.
        Options: nd, r = rows per difference to start at (default: just above the threshold of start),
        iters = number of LP steps, trust and mu (see above), stab = STAB, cap = weight:max edge share,...
  classes=count:flips,...  prior classes as above; nd is then ignored.
"""
import sys, math, time
import numpy as np

# ----------------------------------------------------------------------------------------------
# grids
# LLR grid: Q bins for L = -LMAX .. LMAX in steps of DL; bin M is L = 0. LLRs beyond +-LMAX are clipped
# (saturated): an LLR of 40 is a probability of e^-40 of being wrong, far below where decoding is decided.
DL = 0.05          # LLR step
LMAX = 40.0
M = int(round(LMAX / DL))
Q = 2 * M + 1      # bins -M..M  (index M is L = 0)
LG = (np.arange(Q) - M) * DL       # the LLR of every bin
# G grid for the row side: G = -ln tanh(|L|/2) in steps of GAM, from 0 to NG * GAM = 65.5. G = 0 is a certain
# message, large G an uninformative one. The FFT sum is circular, so a sum of G above 65.5 would wrap around;
# such a sum stands for |L| below 1e-28.
GAM = 0.004        # step of the G = -ln tanh(|L|/2) grid
NG = 1 << 14       # G grid size (G_max = 65.5)
GCAP = 8.0         # cap on the G of one input message (|L| = 6.7e-4). The smallest nonzero |L| on the grid,
                   # DL, has G = 3.7, so the cap only matters if DL is made much smaller.


def g_of(absl):
    """G = -ln tanh(|L|/2) for an array of |L| > 0"""
    return -np.log(np.tanh(np.maximum(absl, 1e-300) / 2.0))


# Index tables for moving mass between the grids. Each value falls between two bins of the other grid; its
# mass is split between them so that the mean is kept (bin _gi gets 1 - _gw, bin _gi + 1 gets _gw).
# LLR grid -> G grid, for the magnitudes |L| = DL .. LMAX (bins 1..M of one side)
_absL = np.arange(1, M + 1) * DL
_G = np.minimum(g_of(_absL), GCAP)
_gi = np.floor(_G / GAM).astype(np.int64)
_gw = _G / GAM - _gi           # weight of the upper bin (mean preserving)
# G grid -> LLR grid: the |L| of every G bin (G = 0 is |L| = LMAX), as bin _li with weight 1 - _lw and bin _li1
# with weight _lw
_Gg = np.arange(NG) * GAM
with np.errstate(divide='ignore'):
    _Lout = np.where(_Gg > 0, -np.log(np.tanh(np.maximum(_Gg, 1e-300) / 2.0)), LMAX)
_Lout = np.minimum(_Lout, LMAX)
_li = np.floor(_Lout / DL).astype(np.int64)
_lw = _Lout / DL - _li
_li1 = np.minimum(_li + 1, M)


def check_update(a, c):
    """Row side of DE: the density (on the LLR grid, sums to 1) of the message a row sends to one of its
    elements, given the density a of the element-to-row messages and N ~ Poisson(c) other elements in the row.

    The output has G = sum of the inputs' G and is negative when an odd number of inputs is negative. The
    inputs are split into positive (mp) and negative (mn) mass on the G grid. The compound Poisson sum of
    mp + mn gives the G density of all outputs; the same sum of mp - mn gives (positive minus negative
    outputs); half their sum and half their difference are the positive and the negative outputs. Inputs of
    exactly 0 are left out of mp and mn, so these sums cover only the case "no input is 0", of mass
    exp(-c a[M]); in the other case the output is 0, and the remaining mass goes to the bin L = 0.
    Unlike de_lp.py, neither a nor the result is rescaled to a mass of exactly 1 (see the top of the file)."""
    z = a[M]
    pos = a[M + 1:]            # L = DL .. LMAX
    neg = a[:M][::-1]          # |L| = DL .. LMAX
    mp = np.zeros(NG)
    mn = np.zeros(NG)
    np.add.at(mp, _gi, pos * (1 - _gw)); np.add.at(mp, _gi + 1, pos * _gw)
    np.add.at(mn, _gi, neg * (1 - _gw)); np.add.at(mn, _gi + 1, neg * _gw)
    A = np.fft.rfft(mp + mn)
    B = np.fft.rfft(mp - mn)
    tot = np.fft.irfft(np.exp(c * (A - 1.0)), NG)      # compound Poisson: sum_N e^-c c^N / N! * (mp + mn)^{*N}
    sgn = np.fft.irfft(np.exp(c * (B - 1.0)), NG)      # the same with the negative inputs counted as -1
    even = np.maximum(0.5 * (tot + sgn), 0.0)          # G density of the outputs with a positive sign
    odd = np.maximum(0.5 * (tot - sgn), 0.0)           # and with a negative sign
    b = np.zeros(Q)
    # back to the LLR grid: positive outputs to the right of L = 0, negative ones mirrored to the left
    np.add.at(b, M + _li, even * (1 - _lw)); np.add.at(b, M + _li1, even * _lw)
    np.add.at(b, M - _li, odd * (1 - _lw)); np.add.at(b, M - _li1, odd * _lw)
    # at least one zero-valued input -> output 0 ; exp(-c z) is the mass computed above
    b[M] += max(0.0, 1.0 - b.sum())
    return b


_FN = 1 << int(math.ceil(math.log2(2 * Q)))      # FFT length for a full (not circular) convolution of two grids


def sat_conv(x, y):
    """The density of the sum of two independent LLRs with densities x and y, on the LLR grid; the mass that
    falls beyond -LMAX or LMAX is put on the end bins (saturation)."""
    full = np.fft.irfft(np.fft.rfft(x, _FN) * np.fft.rfft(y, _FN), _FN)[:2 * Q - 1]   # index k is L = (k - 2M) DL
    full = np.maximum(full, 0.0)                                                       # FFT round-off
    out = full[M:M + Q].copy()
    out[0] += full[:M].sum()
    out[-1] += full[M + Q:].sum()
    return out


def conv_powers(b, degs):
    """{i: b convolved with itself i-1 times} for every weight i in degs (i >= 2): the density of the sum of the
    messages from an element's i-1 other rows. Built from the powers b^1, b^2, b^4, ... (repeated squaring)."""
    need = sorted(set(i - 1 for i in degs))
    out = {}
    # binary powers
    pw = {1: b}
    top = max(need)
    k = 1
    while 2 * k <= top:
        pw[2 * k] = sat_conv(pw[k], pw[k]); k *= 2
    for m in need:
        # b^m as the product of the powers b^bit for the set bits of m
        acc = None
        bit = 1
        mm = m
        while mm:
            if mm & 1:
                acc = pw[bit] if acc is None else sat_conv(acc, pw[bit])
            mm >>= 1; bit <<= 1
        out[m + 1] = acc
    return out


CLASSES = None     # list of (weight, p): prior classes of the variables (weights sum to 1)


def channel1(p):
    """The density of the starting LLR: +L0 with probability 1-p, -L0 with probability p, L0 = ln((1-p)/p).
    L0 falls between two grid bins and each point mass is split between them, keeping the mean."""
    L0 = math.log((1 - p) / p)
    ch = np.zeros(Q)
    i0 = L0 / DL
    lo = int(math.floor(i0)); w = i0 - lo
    ch[M + lo] += (1 - p) * (1 - w); ch[M + lo + 1] += (1 - p) * w
    ch[M - lo] += p * (1 - w); ch[M - lo - 1] += p * w
    return ch


def channel(p):
    """mixture over the prior classes (the argument p is the mean flip probability, unused if CLASSES is set)"""
    if CLASSES is None:
        return channel1(p)
    return sum(w * channel1(pj) for w, pj in CLASSES)


def bhatt(p):
    """The Bhattacharyya number 2 sqrt(p(1-p)) of the starting beliefs, averaged over the prior classes."""
    if CLASSES is None:
        return 2 * math.sqrt(p * (1 - p))
    return sum(w * 2 * math.sqrt(pj * (1 - pj)) for w, pj in CLASSES)


def perr(a):
    """The probability that a message with density a points the wrong way (L = 0 counts half)."""
    return a[:M].sum() + 0.5 * a[M]


_ex = np.exp(-np.arange(1, M + 1) * DL)       # e^{-x} for x = DL .. LMAX
_wpos = 1.0 / (1.0 + _ex)                     # share of the mass at |L| = x that belongs at +x


def symmetrize(a):
    """project onto symmetric densities, a(-x) = e^{-x} a(x). Message densities of BP on a symmetric
    channel are symmetric; the projection removes round-off mass at large negative LLRs, which the
    clipped recursion would otherwise amplify by lam_2 * c per iteration."""
    m = a[M + 1:] + a[:M][::-1]
    out = np.empty_like(a)
    out[M] = a[M]
    out[M + 1:] = m * _wpos
    out[:M] = (m * (1.0 - _wpos))[::-1]
    return out


def de_run(lam, c, p, iters=3000, target=1e-9, record=False, stall=1e-7):
    """Density evolution for the edge mix lam ({weight: edge share}) with c elements per row on average and
    prior p. Returns (decodes, number of iterations run, trajectory).

    decodes is True when the error probability of the element-to-row messages falls below target, False when
    it has not fallen by a relative stall in 5 iterations in a row, or after iters iterations.
    With record=True the trajectory holds one entry per iteration, (e_t, {i: e_t,i}): e_t is the lowest error
    so far before the iteration, e_t,i the error of the message a weight-i element sends out in it. These are
    the numbers the LP of lp_step is built from."""
    ch = channel(p)
    degs = sorted(lam)
    a = ch.copy()
    traj = []
    e_prev = perr(a)
    nstall = 0
    for t in range(iters):
        b = symmetrize(check_update(a, c))                               # row side
        pws = conv_powers(b, degs)
        comps = {i: symmetrize(sat_conv(ch, pws[i])) for i in degs}     # element side, per weight
        if record:
            traj.append((e_prev, {i: perr(comps[i]) for i in degs}))
        a = sum(lam[i] * comps[i] for i in degs)
        e = perr(a)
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


def node_to_edge(f):
    """(edge mix lam, kbar) for the node mix f"""
    kb = sum(i * v for i, v in f.items())
    return {i: i * v / kb for i, v in f.items() if v > 0}, kb


def edge_to_node(lam):
    """(node mix f, kbar) for the edge mix lam"""
    s = sum(v / i for i, v in lam.items())
    return {i: (v / i) / s for i, v in lam.items()}, 1.0 / s


def threshold(f, nd, lo=4.0, hi=24.0, tol=0.01, iters=4000):
    """The smallest r = l/d (rows per difference) at which DE decodes the node mix f at n/d = nd, to within tol;
    None if it does not decode at hi. Bisection between lo and hi; lo is assumed not to decode. The defaults
    cover the priors this file is used for."""
    p = 1.0 / nd
    lam, kb = node_to_edge(f)
    def ok(r):
        c = kb / (r * p)
        return de_run(lam, c, p, iters=iters)[0]
    if not ok(hi):
        return None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if ok(mid): hi = mid
        else: lo = mid
    return hi


# ----------------------------------------------------------------------------------------------
# tiny dense LP:  maximise c.x  s.t.  A x <= b, x >= 0   (b >= 0 after shifting), Bland's rule
def simplex(cvec, A, b, max_iter=20000):
    """maximise cvec.x  s.t.  A x <= b, x >= 0, with b >= 0 (the origin is feasible). Dense tableau.
    Pricing: the first column with a negative reduced cost (Bland's rule); a pivot must be larger than 1e-9.
    RuntimeError if the LP is unbounded. The result is not checked against the constraints.

    Returns x. The rows are scaled because the coefficients of the LP of lp_step span many orders of
    magnitude."""
    m, n = A.shape
    # row scaling: late trajectory rows have coefficients of 1e-8 and smaller
    sc = np.abs(A).max(axis=1)
    sc[sc < 1e-300] = 1.0
    A = A / sc[:, None]
    b = b / sc
    # tableau: m constraint rows [A | slack identity | b] and the objective row [-cvec | 0 | 0] at the bottom
    T = np.zeros((m + 1, n + m + 1))
    T[:m, :n] = A
    T[:m, n:n + m] = np.eye(m)
    T[:m, -1] = b
    T[m, :n] = -cvec
    basis = list(range(n, n + m))
    for _ in range(max_iter):
        col = -1
        for j in range(n + m):
            if T[m, j] < -1e-12:
                col = j; break
        if col < 0:
            break
        # ratio test: the row that limits the step first
        ratios = np.full(m, np.inf)
        posr = T[:m, col] > 1e-9
        ratios[posr] = T[:m, -1][posr] / T[:m, col][posr]
        row = int(np.argmin(ratios))
        if not np.isfinite(ratios[row]):
            raise RuntimeError('unbounded LP')
        T[row] /= T[row, col]
        for r in range(m + 1):
            if r != row and abs(T[r, col]) > 1e-15:
                T[r] -= T[r, col] * T[row]
        basis[row] = col
    x = np.zeros(n + m)
    for r, bi in enumerate(basis):
        x[bi] = T[r, -1]
    return x[:n]


STAB = 0.98   # stability margin (command line: stab=): lam_2 * c * 2 sqrt(p(1-p)) must stay below this
CAPS = {}     # degree -> max edge fraction (command line: cap=3:0.15,2:0.05)


def lp_step(lam, degs, c, p, mu=0.002, trust=0.03, iters=4000):
    """One LP improvement of the edge mix lam over the weights degs, at fixed c (the LP is written out at the
    top of the file). Returns (new edge mix, DE iterations of the current mix); the new mix is None if the
    current mix does not decode at this c.

    Stability: when almost every message is right, a wrong message lives on only through elements of weight 2
    (one row in, one row out), and each row passes it on to its c other elements; it dies out if
    lam_2 * c * B < 1, where B = bhatt(p) is the Bhattacharyya number of the starting beliefs. STAB < 1
    leaves a margin. The recorded steps stop at an error of 1e-8, so near zero error only this condition
    holds the mix in check."""
    cur = {i: lam.get(i, 0.0) for i in degs}
    okc, nit, traj = de_run(cur, c, p, iters=iters, record=True)
    if not okc:
        return None, nit
    x0 = np.array([cur[i] for i in degs])
    n = len(degs)
    # the trust region as bounds lo <= x <= hi
    lo = np.maximum(x0 - trust, 0.0)
    hi = np.minimum(x0 + trust, 1.0)
    rows = []; rhs = []        # the constraints as rows . x <= rhs
    # the recorded DE steps; at most 400 of them, evenly spaced (DE can run for thousands of iterations)
    idx = list(range(len(traj)))
    if len(idx) > 400:
        idx = sorted(set(np.linspace(0, len(traj) - 1, 400).astype(int).tolist()))
    for t in idx:
        e_t, ei = traj[t]
        if e_t < 1e-8:
            continue           # steps where the error is already tiny carry no information for the LP
        rows.append([ei[i] for i in degs]); rhs.append((1 - mu) * e_t)
    # stability: lam_2 * c * 2 sqrt(p(1-p)) <= STAB   (rho'(1) = c for Poisson rows)
    if 2 in degs:
        r_ = [0.0] * n; r_[degs.index(2)] = c * bhatt(p); rows.append(r_); rhs.append(STAB)
    for dg, capv in CAPS.items():   # optional caps on edge fractions (finite-length robustness)
        if dg in degs:
            r_ = [0.0] * n; r_[degs.index(dg)] = 1.0; rows.append(r_); rhs.append(capv)
    A = np.array(rows); bvec = np.array(rhs)
    # equality sum x = 1  ->  two inequalities
    A = np.vstack([A, np.ones(n), -np.ones(n)])
    bvec = np.concatenate([bvec, [1.0], [-1.0]])
    # Rewrite in u = x - lo, then add the trust region as 0 <= u <= hi - lo: A2 u <= b2
    b2 = bvec - A @ lo
    A2 = np.vstack([A, np.eye(n), -np.eye(n)])
    b2 = np.concatenate([b2, hi - lo, np.zeros(n)])
    # The current mix u0 = x0 - lo may violate its own step constraints by the margin mu; such rows are loosened
    # to just admit u0, so that the current mix is always feasible.
    u0 = x0 - lo
    slack = b2 - A2 @ u0
    b2 = np.where(slack < 0, A2 @ u0 + 1e-12, b2)
    # simplex() needs the origin to be feasible and variables >= 0. Write u = u0 + w+ - w- with w+, w- >= 0:
    # the origin w = 0 is the current mix, and the right-hand sides b2 - A2 u0 are >= 0.
    A3 = np.hstack([A2, -A2])
    b3 = b2 - A2 @ u0
    b3 = np.maximum(b3, 0.0)
    obj = np.array([1.0 / i for i in degs])
    c3 = np.concatenate([obj, -obj])
    w = simplex(c3, A3, b3)
    x = x0 + w[:n] - w[n:]
    x = np.maximum(x, 0.0); x /= x.sum()
    return {i: float(x[k]) for k, i in enumerate(degs)}, nit


def parse_mix(s):
    """A mix string "weight:fraction,..." as a dict {weight: fraction}, the fractions scaled to sum to 1."""
    out = {}
    for item in s.split(','):
        a, b = item.split(':'); out[int(a)] = float(b)
    tot = sum(out.values())
    return {i: v / tot for i, v in out.items()}


def fmt(f):
    """A mix dict as a string with 4 decimals; fractions below 5e-5 are left out."""
    return ','.join('%d:%.4f' % (i, v) for i, v in sorted(f.items()) if v > 5e-5)


def main():
    """Command line: mode thr or opt, see the top of the file."""
    mode = sys.argv[1]
    kv = dict(a.split('=', 1) for a in sys.argv[3:] if '=' in a)
    global STAB, CAPS
    STAB = float(kv.get('stab', 0.98))
    if 'cap' in kv:
        CAPS = {int(x.split(':')[0]): float(x.split(':')[1]) for x in kv['cap'].split(',')}
    global CLASSES
    nd = float(kv.get('nd', 101))
    p = 1.0 / nd
    # the limit log2 C(n, d) / d in bits per difference, at d = 10^6 (close to its value at unlimited size)
    LB = (math.lgamma(nd * 1e6 + 1) - math.lgamma(1e6 + 1) - math.lgamma(nd * 1e6 - 1e6 + 1)) / math.log(2) / 1e6
    if 'classes' in kv:        # classes=count:flips,count:flips  e.g. 96910:1000,1212000:1000
        cl = [tuple(float(x) for x in it.split(':')) for it in kv['classes'].split(',')]
        N = sum(c_ for c_, _ in cl); D = sum(d_ for _, d_ in cl)      # all variables, all expected ones
        CLASSES = [(c_ / N, d_ / c_) for c_, d_ in cl]
        p = D / N; nd = 1.0 / p
        h2 = lambda q: -(q * math.log2(q) + (1 - q) * math.log2(1 - q))
        LB = sum(c_ * h2(d_ / c_) for c_, d_ in cl) / D               # entropy, bits per expected one
        print('classes %s  mean p %.3e  LB %.4f bits per expected flip' % (CLASSES, p, LB), flush=True)
    if mode == 'thr':
        f = parse_mix(sys.argv[2])
        t0 = time.time()
        r = threshold(f, nd, tol=float(kv.get('tol', 0.01)))
        print('mix %s kbar %.3f  DE threshold r = %s  (cost/LB %.4f, LB %.4f bits/elem)  %.0fs' % (
            fmt(f), sum(i * v for i, v in f.items()), r, (r or 0) / LB, LB, time.time() - t0), flush=True)
    elif mode == 'opt':
        # Each step: at the current r, c = kbar / (r p) fixes the row density; the LP lowers kbar at that c,
        # which lowers r. The new mix is kept if DE decodes it; otherwise the trust region shrinks and the
        # margin mu grows. If the current mix does not decode at r, r is raised a little and the best mix
        # so far is taken up again.
        degs = [int(x) for x in sys.argv[2].split(',')]
        f = parse_mix(kv['start'])
        lam, kb = node_to_edge(f)
        lam = {i: lam.get(i, 0.0) for i in degs}
        r = float(kv.get('r', 0)) or threshold(f, nd, tol=0.02) * 1.003
        iters = int(kv.get('iters', 40))
        trust = float(kv.get('trust', 0.03))
        mu = float(kv.get('mu', 0.002))
        best = (r, dict(lam))
        print('start r=%.4f %s' % (r, fmt(edge_to_node({i: v for i, v in lam.items() if v > 0})[0])), flush=True)
        for it in range(iters):
            fcur, kb = edge_to_node({i: v for i, v in lam.items() if v > 0})
            c = kb / (r * p)
            new, nit = lp_step(lam, degs, c, p, mu=mu, trust=trust)
            if new is None:
                # current mix does not decode at this r: back off
                r *= 1.004; lam = dict(best[1]); trust *= 0.7
                print('it %d: not decodable, back off to r=%.4f trust=%.4f' % (it, r, trust), flush=True)
                continue
            fn, kbn = edge_to_node({i: v for i, v in new.items() if v > 1e-9})
            rn = kbn / (c * p)          # same c, fewer edges -> fewer rows
            # verify the new mix at (rn, c)
            lam_n = {i: new.get(i, 0.0) for i in degs}
            okn = de_run(lam_n, c, p, iters=4000)[0]
            print('it %d: r %.4f -> %.4f  %s  kbar %.3f  (DE iters %d) %s' % (
                it, r, rn, 'ok ' if okn else 'FAIL', kbn, nit, fmt(fn)), flush=True)
            if okn and rn < r - 1e-6:
                lam, r = lam_n, rn
                best = (r, dict(lam))
            else:
                trust *= 0.6; mu *= 1.5
                if trust < 1e-3: break
        fb, kbb = edge_to_node({i: v for i, v in best[1].items() if v > 1e-9})
        print('BEST r=%.4f cost/LB=%.4f kbar=%.3f mix %s' % (best[0], best[0] / LB, kbb, fmt(fb)), flush=True)


if __name__ == '__main__':
    main()
