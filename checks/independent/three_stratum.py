"""Independent floating-point evaluator of the global-null Simes rejection probability
for a three-stratum target law: a low atom, a continuous (uniform) middle stratum
and a high atom, with raw weights (wL, wM, wT) and target masses (QL, QM, QT).

Written from the rank formula (1) of the paper, not from the supplied scripts.
Method (different from the supplied scripts' prefix/suffix combinatorics):
  * condition on calibration counts (a, d) and on the number lM of middle tests;
  * non-middle tests are i.i.d. given the calibration counts; middle tests are
    exchangeable, with cell occupancies uniform over weak compositions (Polya urn,
    obtained by integrating the Dirichlet spacings of the middle calibration scores);
  * sweep the p-value axis through elementary segments, thinning binomially, and
    kill states that cross a BH threshold; after the last middle cell, a vectorised
    forward recursion over the remaining thresholds handles the i.i.d. upper part.
Exact rationals are used for all breakpoints; probabilities are float64.
"""
from fractions import Fraction as F
from math import comb, lgamma, log, exp
import numpy as np

LOGF = np.array([lgamma(i + 1) for i in range(2000)])

from functools import lru_cache
@lru_cache(maxsize=None)
def binom_row(N, p):
    """pmf of Bin(N,p) as a tuple, length N+1."""
    if p <= 0:
        return tuple([1.0] + [0.0] * N)
    if p >= 1:
        return tuple([0.0] * N + [1.0])
    lp, lq = log(p), log1m(p)
    return tuple([exp(LOGF[N] - LOGF[k] - LOGF[N - k] + k * lp + (N - k) * lq) for k in range(N + 1)])

def log1m(p):
    return float(np.log1p(-p))

def suffix_table(X, m, thresholds, lstart, hmax):
    """S[h] = P(no crossing at thresholds > X | h p-values placed so far, the remaining
    m-h are i.i.d. uniform on [lstart, 1]), for h = 0..hmax. Thresholds: list of
    Fractions t_1..t_m. lstart >= X."""
    ks = [k for k in range(1, m + 1) if thresholds[k - 1] > X]
    M = np.zeros((hmax + 1, m + 1))
    for h in range(hmax + 1):
        M[h, h] = 1.0
    prev = lstart
    cvec = np.arange(m + 1)
    for k in ks:
        t = thresholds[k - 1]
        if t > prev:
            p = float((t - prev) / (1 - prev))
            # transition T[c, c'] = Bin(m-c, p)(c'-c)
            T = np.zeros((m + 1, m + 1))
            lp, lq = np.log(p), np.log1p(-p)
            for c in range(m + 1):
                N = m - c
                j = np.arange(N + 1)
                T[c, c:] = np.exp(LOGF[N] - LOGF[j] - LOGF[N - j] + j * lp + (N - j) * lq)
            M = M @ T
            prev = t
        M[:, k:] = 0.0          # count must be <= k-1 at t_k
    return M.sum(axis=1)

def no_rejection_given_counts(a, d, n, m, q, Q, w):
    QL, QM, QT = Q
    wL, wM, wT = w
    c = n - a - d
    W = wL * a + wM * d + wT * c
    th = [q * F(k, m) for k in range(1, m + 1)]
    uL = F(wL * (a + 1), W + wL)
    cell = [F(wL * a + wM * i, W + wM) for i in range(d + 2)]   # cell i = [cell[i], cell[i+1]]
    lT = F(wL * a + wM * d, W + wT)
    X = max(uL, cell[-1])
    piL = QL / (QL + QT) if QL + QT > 0 else F(0)
    piT = 1 - piL
    def G(x):   # non-middle CDF
        g = F(0)
        if piL:
            g += piL * min(x, uL) / uL
        if x > lT:
            g += piT * (x - lT) / (1 - lT)
        return g
    pts = {F(0), X, uL, lT} | set(cell) | {t for t in th if t <= X}
    pts = sorted(p for p in pts if 0 <= p <= X)
    thr_index = {t: k for k, t in enumerate(th, 1) if t <= X}
    cell_start = {cell[i]: i for i in range(d + 1)}
    J = next((k for k in range(1, m + 1) if th[k - 1] >= X), m + 1)
    # lM >= J forces a crossing at t_J (all middle p-values are <= X <= t_J); if X > t_m, J = m+1
    lmax = min(m, J - 1)
    lstart = max(lT, X)
    hmax = min(m, J - 1) if J <= m else m
    S = suffix_table(X, m, th, lstart, hmax)
    total = 0.0
    QMf = float(QM)
    for lM in range(0, lmax + 1):
        wgt = comb(m, lM) * QMf ** lM * (1 - QMf) ** (m - lM)
        if wgt == 0.0:
            continue
        nm = m - lM
        # state: (u, aM, rC) -> prob
        state = {(0, 0, 0): 1.0}
        cur_cell = None
        for s0, s1 in zip(pts[:-1], pts[1:]):
            if s0 in cell_start:
                i = cell_start[s0]
                cur_cell = i
                K = d - i + 1
                nxt = {}
                for (u, aM, rC), pr in state.items():
                    r = lM - aM
                    if K == 1:
                        alloc = [(r, 1.0)]
                    else:
                        den = comb(r + K - 1, K - 1)
                        alloc = [(cc, comb(r - cc + K - 2, K - 2) / den) for cc in range(r + 1)]
                    for cc, pa in alloc:
                        key = (u, aM + cc, rC + cc)
                        nxt[key] = nxt.get(key, 0.0) + pr * pa
                state = nxt
            if cur_cell is not None and s0 >= cell[cur_cell + 1]:
                cur_cell = None
            # within-segment thinning
            pm = float((s1 - s0) / (cell[cur_cell + 1] - s0)) if cur_cell is not None else 0.0
            G0 = G(s0)
            pn = float((G(s1) - G0) / (1 - G0)) if G0 < 1 else 0.0
            kcap = thr_index.get(s1)
            nxt = {}
            for (u, aM, rC), pr in state.items():
                placed = u + aM - rC
                rowm = binom_row(rC, pm) if rC else (1.0,)
                rown = binom_row(nm - u, pn) if nm - u else (1.0,)
                for x1, p1 in enumerate(rowm):
                    if p1 == 0.0:
                        continue
                    for x2, p2 in enumerate(rown):
                        if p2 == 0.0:
                            continue
                        tot = placed + x1 + x2
                        if kcap is not None and tot > kcap - 1:
                            break
                        key = (u + x2, aM, rC - x1)
                        nxt[key] = nxt.get(key, 0.0) + pr * p1 * p2
            state = nxt
        acc = 0.0
        for (u, aM, rC), pr in state.items():
            assert rC == 0 and aM == lM
            h = u + aM
            if h <= hmax:
                acc += pr * S[h]
        total += wgt * acc
    return total

def rejection(n, m, q, Q, w, tail=1e-17, verbose=False):
    """Return (lower, upper) for the rejection probability."""
    QL, QM, QT = Q
    wL, wM, wT = w
    Z = QL / wL + QM / wM + QT / wT
    PL, PM, PT = float(QL / wL / Z), float(QM / wM / Z), float(QT / wT / Z)
    import mpmath as mp
    mp.mp.dps = 30
    lPL, lPM, lPT = (mp.log(mp.mpf(x.numerator) / x.denominator) if x > 0 else None for x in (QL / wL / Z, QM / wM / Z, QT / wT / Z))
    covered = 0.0
    acc = 0.0
    count = 0
    for a in range(0, n + 1):
        any_a = False
        for d in range(0, n - a + 1):
            if (lPL is None and a) or (lPM is None and d) or (lPT is None and n - a - d):
                continue
            lp = mp.loggamma(n + 1) - mp.loggamma(a + 1) - mp.loggamma(d + 1) - mp.loggamma(n - a - d + 1) + (a * lPL if a else 0) + (d * lPM if d else 0) + ((n - a - d) * lPT if n - a - d else 0)
            pr = float(mp.e ** lp)
            if pr < tail:
                if d > n * PM * 3 + 50:
                    break
                continue
            any_a = True
            N = no_rejection_given_counts(a, d, n, m, q, Q, w)
            acc += pr * (1.0 - N)
            covered += pr
            count += 1
        if not any_a and a > n * PL * 3 + 50:
            break
    lower = acc
    upper = acc + (1 - covered)
    if verbose:
        print("states", count, "uncovered mass", 1 - covered)
    return lower, upper

_LF = {}
def LOGF_big(k):
    v = _LF.get(k)
    if v is None:
        v = lgamma(k + 1); _LF[k] = v
    return v

if __name__ == "__main__":
    import sys, time
    t0 = time.time()
    Q = (F(1, 2000), F(5, 2000), F(1994, 2000))
    lo, hi = rejection(19999, 100, F(1, 20), Q, (1, 2, 1), verbose=True)
    print("three-stratum witness, independent float DP: [%.15f, %.15f]  (%.0f s)" % (lo, hi, time.time() - t0))
