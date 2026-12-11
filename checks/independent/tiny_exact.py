"""Exact rational check of three_stratum.py at tiny sizes by a third route:
write the conditional rejection probability given the middle spacings g as a polynomial
in g, and integrate it against the flat Dirichlet law with the moment formula
E[prod g_i^{k_i}] = d! prod k_i! / (d + sum k_i)!.  No occupancy combinatorics.
Run: uv run --with sympy --with numpy --with mpmath python3 -I tiny_exact.py
"""
from fractions import Fraction as F
from math import comb, factorial
import itertools, sys
import sympy as sp
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from three_stratum import no_rejection_given_counts, rejection

def exact_no_rej(a, d, n, m, q, Q, w):
    QL, QM, QT = Q
    wL, wM, wT = w
    c = n - a - d
    W = wL * a + wM * d + wT * c
    th = [q * F(k, m) for k in range(0, m + 1)] + [F(1)]   # t_0=0..t_m, then 1
    uL = F(wL * (a + 1), W + wL)
    cell = [F(wL * a + wM * i, W + wM) for i in range(d + 2)]
    lT = F(wL * a + wM * d, W + wT)
    g = sp.symbols("g0:%d" % (d + 1))
    def overlap(lo, hi, A, B):
        return max(F(0), min(hi, B) - max(lo, A))
    bands = []
    for k in range(m + 1):
        lo, hi = th[k], th[k + 1]
        p = sp.Rational(0)
        if QL:
            p += sp.Rational(QL) * sp.Rational(overlap(lo, hi, F(0), uL) / uL)
        p += sp.Rational(QT) * sp.Rational(overlap(lo, hi, lT, F(1)) / (1 - lT))
        for i in range(d + 1):
            o = overlap(lo, hi, cell[i], cell[i + 1])
            if o:
                p += sp.Rational(QM) * g[i] * sp.Rational(o / (cell[i + 1] - cell[i]))
        bands.append(sp.expand(p))
    # no rejection: cumulative count through band k-1 (i.e. below t_k) <= k-1, k=1..m
    total = sp.Rational(0)
    def rec(k, cum, poly, denom):
        nonlocal total
        if k == m:      # last band (t_m, 1]
            rest = m - cum
            total += poly * bands[m] ** rest / factorial(rest) * factorial(m) / denom
            return
        for cc in range(0, m - cum + 1):
            if cum + cc > k:      # after band k (ending at t_{k+1}) need count <= k
                break
            rec(k + 1, cum + cc, poly * bands[k] ** cc, denom * factorial(cc))
    rec(0, 0, sp.Rational(1), 1)
    P = sp.Poly(sp.expand(total), *g)
    val = sp.Rational(0)
    for mon, coef in P.terms():
        s = sum(mon)
        val += coef * sp.Rational(factorial(d) * sp.prod([factorial(x) for x in mon]), factorial(d + s))
    return F(int(sp.numer(val)), int(sp.denom(val)))

cases = [
    (5, 3, F(1, 2), (F(1, 8), F(2, 8), F(5, 8)), (1, 2, 1)),
    (6, 3, F(3, 5), (F(1, 10), F(3, 10), F(6, 10)), (1, 2, 1)),
    (4, 4, F(1, 2), (F(1, 6), F(2, 6), F(3, 6)), (1, 3, 2)),
    (7, 2, F(9, 10), (F(0), F(1, 2), F(1, 2)), (1, 2, 1)),
]
worst = 0.0
for n, m, q, Q, w in cases:
    tot_exact = F(0)
    Z = sum(Qi / wi for Qi, wi in zip(Q, w))
    P = [Qi / wi / Z for Qi, wi in zip(Q, w)]
    for a in range(n + 1):
        for d in range(n - a + 1):
            pr = F(factorial(n), factorial(a) * factorial(d) * factorial(n - a - d)) * P[0] ** a * P[1] ** d * P[2] ** (n - a - d)
            if pr == 0:
                continue
            e = exact_no_rej(a, d, n, m, q, Q, w)
            f = no_rejection_given_counts(a, d, n, m, q, Q, w)
            worst = max(worst, abs(float(e) - f))
            tot_exact += pr * (1 - e)
    lo, hi = rejection(n, m, q, Q, w, tail=0.0)
    print("n=%d m=%d q=%s Q=%s w=%s: exact R = %s = %.15f ; float DP [%.15f, %.15f]" % (n, m, q, [str(x) for x in Q], w, tot_exact, float(tot_exact), lo, hi))
    assert abs(float(tot_exact) - lo) < 1e-13
print("max |exact - DP| over all conditional values:", worst)
assert worst < 1e-13
print("tiny exact Dirichlet-moment check passed")
