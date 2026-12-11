"""Independent checks of the global-null constants (written from the definitions,
not from the supplied scripts).

(a) Exact rational check, for small m, that the band curvature defined through the
    Hessian of the Simes rejection polynomial equals the forced-count formula.
(b) The Borel recurrence C(q), the log 2 threshold, the root q2 of d_2, and the
    identity C(q) = (1-q)(1-e^{-q}) on (log 2, q2].
(c) Lim's positive-curvature condition: all K_1..K_{m-1} > 0 iff q < m(1-2^{-1/(m-2)}).
(d) The finite-batch first-order optimum M_{m,B} and the first-order excess of the
    100-test design; the witness law's own first-order excess.
(e) The finite bound: C_m(q,x), its refinement by d companions, and the resulting
    certified upper bound for the 100-test design.
Run: uv run python3 -I constants.py
"""
from fractions import Fraction as F
from math import comb, factorial, exp, log
import itertools
import mpmath as mp

mp.mp.dps = 40

# ---------- (a) Hessian of the Simes rejection polynomial, exactly ----------
def no_rej_poly(m, pis):
    """pis: list of m+1 band probabilities, each a polynomial in eps given as a list
    of Fractions [c0,c1,c2] (truncated at degree 2). Returns P(no rejection) as a
    degree-2 truncated polynomial. Bands: (0,t1],(t1,t2],...,(t_m,1].
    No rejection iff #{p <= t_j} <= j-1 for all j=1..m."""
    def mul(p, r):
        out = [F(0)] * 3
        for i in range(3):
            for j in range(3 - i):
                out[i + j] += p[i] * r[j]
        return out
    def power(p, c):
        out = [F(1), F(0), F(0)]
        for _ in range(c):
            out = mul(out, p)
        return out
    # DP over bands: state = cumulative count; weight includes 1/c! factors.
    state = {0: [F(1), F(0), F(0)]}
    for band in range(m + 1):
        nxt = {}
        for cnt, poly in state.items():
            maxc = m - cnt
            for c in range(maxc + 1):
                new = cnt + c
                # after band `band` (which ends at t_{band+1}) we need new <= band
                if band < m and new > band:
                    break
                term = mul(poly, power(pis[band], c))
                term = [x / factorial(c) for x in term]
                acc = nxt.get(new, [F(0)] * 3)
                nxt[new] = [acc[i] + term[i] for i in range(3)]
        state = nxt
    tot = state.get(m, [F(0)] * 3)
    return [x * factorial(m) for x in tot]

def curvature_hessian(m, q, k):
    """K(z) for z in band k (k=0..m) via the second derivative of psi along the
    mixture direction (1-eps)U + eps*delta_z, divided by m(m-1)."""
    t = [q * F(i, m) for i in range(m + 1)] + [F(1)]
    pis = []
    for b in range(m + 1):
        length = t[b + 1] - t[b]
        ind = 1 if b == k else 0
        pis.append([length, F(ind) - length, F(0)])
    poly = no_rej_poly(m, pis)
    # psi = 1 - P(no rej); second derivative = 2 * eps^2 coefficient of psi
    return -2 * poly[2] / (m * (m - 1))

def curvature_forced(m, q, k):
    t = lambda j: q * F(j, m)
    def p(r, j):
        if j < r:
            return F(0)
        return comb(m - r, j - r) * t(j) ** (j - r) * (1 - t(j)) ** (m - j - 1) * (1 - q)
    return 2 * sum((p(2, j) - p(1, j)) / j for j in range(k + 1, m + 1))

def check_a():
    worst = 0
    for m in range(3, 8):
        for q in (F(1, 20), F(1, 2), F(4, 5), F(19, 20)):
            for k in range(0, m + 1):
                a = curvature_hessian(m, q, k)
                b = curvature_forced(m, q, k)
                assert a == b, (m, q, k, a, b)
            # sum over bands 0..m-1 is zero, K_m = 0
            assert sum(curvature_forced(m, q, k) for k in range(m)) == 0
            assert curvature_forced(m, q, m) == 0
            assert curvature_forced(m, q, 0) == -(1 - q)
    print("(a) Hessian band curvature == forced-count formula, exactly, m=3..7, q in {1/20,1/2,4/5,19/20}")

# ---------- (b) Borel recurrence ----------
def borel(j, q):
    return mp.e ** (-q * j) * (q * j) ** (j - 1) / mp.factorial(j)

def C_of_q(q, kmax=4000):
    q = mp.mpf(q)
    d = mp.mpf(-1)
    s = mp.mpf(1)  # (-d_0)_+
    for k in range(1, kmax):
        d = d + 2 * borel(k, q) * (1 - (k - 1) / (q * k))
        if d >= 0:
            break
        s += -d
    return (1 - q) / 2 * s

def d2(q):
    return 2 * mp.e ** (-q) - 1 + (2 * q - 1) * mp.e ** (-2 * q)

def check_b():
    for q in ("0.05", "0.1", "0.5", str(mp.log(2)), "0.7", "0.8", "0.9"):
        print("   C(%s) = %s   (1-q)/2 = %s" % (mp.nstr(mp.mpf(q), 6), mp.nstr(C_of_q(q), 12), mp.nstr((1 - mp.mpf(q)) / 2, 12)))
    q2 = mp.findroot(d2, 0.82)
    print("   q2 (root of d_2) =", mp.nstr(q2, 12))
    for q in mp.linspace(mp.log(2) + mp.mpf("1e-6"), q2 - mp.mpf("1e-9"), 25):
        assert abs(C_of_q(q) - (1 - q) * (1 - mp.e ** (-q))) < mp.mpf("1e-30")
    for q in mp.linspace(mp.mpf("0.001"), mp.log(2) - mp.mpf("1e-9"), 25):
        assert abs(C_of_q(q) - (1 - q) / 2) < mp.mpf("1e-30")
    for q in mp.linspace(q2 + mp.mpf("1e-4"), mp.mpf("0.999"), 25):
        assert C_of_q(q) > (1 - q) * (1 - mp.e ** (-q)) + mp.mpf("1e-12")
    print("(b) C(q)=(1-q)/2 on (0,log2); C(q)=(1-q)(1-e^-q) on (log2,q2]; strictly larger above q2")
    return q2

# ---------- (c) positive-curvature condition ----------
def K_float(m, q):
    """K_0..K_m in mpmath via the forced-count formula."""
    q = mp.mpf(q)
    t = lambda j: q * j / m
    p = {}
    for r in (1, 2):
        for j in range(r, m + 1):
            p[r, j] = mp.binomial(m - r, j - r) * t(j) ** (j - r) * (1 - t(j)) ** (m - j - 1) * (1 - q)
    K = [mp.mpf(0)] * (m + 1)
    acc = mp.mpf(0)
    for j in range(m, 0, -1):
        acc += (p.get((2, j), 0) - p.get((1, j), 0)) / j
        K[j - 1] = 2 * acc
    return K

def check_c():
    bad = 0
    for m in list(range(3, 41)) + [60, 100]:
        thr = m * (1 - mp.mpf(2) ** (-mp.mpf(1) / (m - 2)))
        for q in (thr * mp.mpf("0.999"), thr * mp.mpf("1.001")):
            if q >= 1:
                continue
            K = K_float(m, q)
            allpos = all(K[k] > 0 for k in range(1, m))
            # sign pattern: negatives form an initial segment, then positives
            signs = [1 if K[k] > 0 else (-1 if K[k] < 0 else 0) for k in range(m)]
            first_pos = next((i for i, s in enumerate(signs) if s > 0), m)
            assert all(s <= 0 for s in signs[:first_pos]) and all(s > 0 for s in signs[first_pos:]), (m, q)
            if allpos != (q < thr):
                bad += 1
    assert bad == 0
    print("(c) K_1..K_{m-1} all positive iff q < m(1-2^{-1/(m-2)}): checked m=3..40,60,100 at +-0.1% of the threshold; single sign change confirmed")

# ---------- (d) finite-batch optimum and the 100-test design ----------
def M_mB(m, q, B):
    K = K_float(m, q)
    band = mp.mpf(q) / m
    vals = sorted([k for k in K[:m] if k > 0], reverse=True)
    cB = 1 - mp.mpf(1) / B
    best = mp.mpf(0); bests = 0
    s = mp.mpf(0); integral = mp.mpf(0)
    for kv in vals:
        # on this piece, f(u) = (1 - cB (s+u)) (integral + kv u), u in [0, band]
        # derivative: -cB(integral+kv u) + kv(1-cB(s+u)) = 0
        cand = [mp.mpf(0), band]
        if cB > 0:
            u = (kv * (1 - cB * s) - cB * integral) / (2 * cB * kv)
            if 0 < u < band:
                cand.append(u)
        for u in cand:
            val = (1 - cB * (s + u)) * (integral + kv * u)
            if val > best:
                best, bests = val, s + u
        s += band; integral += kv * band
    return best, bests, K

def check_d():
    m, q, B, n = 100, mp.mpf("0.05"), 2, 19999
    M, s, K = M_mB(m, q, B)
    first = m * (m - 1) / (2 * mp.mpf(n)) * (B - 1) * M
    print("   M_{100,2}(0.05) =", mp.nstr(M, 15), " optimal s =", mp.nstr(s, 10), "= %s bands" % mp.nstr(s / (q / m), 8))
    print("   first-order optimum excess (n=19,999):", mp.nstr(first, 12))
    # witness: Q=(1,5,1994)/2000 with weights (1,2,1); P = Q/w normalised.
    QL, QM, QT = mp.mpf(1) / 2000, mp.mpf(5) / 2000, mp.mpf(1994) / 2000
    mu = 1 / (QL / 1 + QM / 2 + QT / 1)   # E_P w = 1/E_Q[1/w]
    vL, vM, vT = 1 / mu, 2 / mu, 1 / mu
    band = q / m
    # low atom = band 0 exactly: a_S = f constant there -> m(m-1)K_0
    low = vL * QL * K[0]
    mid = vM * band * sum(K[1:6])
    # top atom: Z uniform on [6 band, 1]; a = average of f; quadratic form via Hessian
    top = vT * QT * top_atom_form(m, q, 6 * band) / (m * (m - 1))
    witness = m * (m - 1) / (2 * mp.mpf(n)) * (low + mid + top)
    print("   witness own first-order excess:", mp.nstr(witness, 12), " (low, mid, top parts in units of m(m-1)/2n:", mp.nstr(low, 8), mp.nstr(mid, 8), mp.nstr(top, 8), ")")
    # table of m M_{m,B}/q for comparison with the paper's finite-m table
    for mm in (10, 100, 1000):
        for BB in (2, 10**9):
            MM, _, _ = M_mB(mm, q, BB)
            print("   m=%d B=%s: m*M/q = %s" % (mm, BB, mp.nstr(mm * MM / q, 8)))
    return first, witness

def top_atom_form(m, q, l):
    """a^T H a for a = average of f(z) over z uniform on [l,1], computed as
    2 x eps^2 coefficient of psi(t + eps a) with a DP in mpmath (degree-2 truncation)."""
    q = mp.mpf(q)
    t = [q * i / m for i in range(m + 1)] + [mp.mpf(1)]
    # a_i = (|[l,1] intersect [0,t_i]|)/(1-l) - t_i  -> band masses of the perturbation
    def G(x):  # perturbing CDF: uniform on [l,1]
        return max(mp.mpf(0), min(mp.mpf(1), (x - l) / (1 - l)))
    pis = []
    for b in range(m + 1):
        length = t[b + 1] - t[b]
        pis.append((length, (G(t[b + 1]) - G(t[b])) - length))
    # P(no rej)(eps) = m! sum prod (pi_b + eps delta_b)^{c_b}/c_b!  -> keep eps^0..eps^2
    state = {0: [mp.mpf(1), mp.mpf(0), mp.mpf(0)]}
    for band_i in range(m + 1):
        p0, p1 = pis[band_i]
        # coefficients of (p0 + eps p1)^c / c!  up to eps^2
        nxt = {}
        for cnt, poly in state.items():
            for c in range(0, m - cnt + 1):
                new = cnt + c
                if band_i < m and new > band_i:
                    break
                fc = mp.factorial(c)
                e0 = p0 ** c / fc
                e1 = c * p0 ** (c - 1) * p1 / fc if c >= 1 else mp.mpf(0)
                e2 = c * (c - 1) / 2 * p0 ** (c - 2) * p1 ** 2 / fc if c >= 2 else mp.mpf(0)
                term = [poly[0] * e0, poly[0] * e1 + poly[1] * e0, poly[0] * e2 + poly[1] * e1 + poly[2] * e0]
                acc = nxt.get(new, [mp.mpf(0)] * 3)
                nxt[new] = [acc[i] + term[i] for i in range(3)]
        state = nxt
    tot = [x * mp.factorial(m) for x in state[m]]
    return -2 * tot[2]

# ---------- (e) finite bound ----------
def C_m(q, x, m):
    q, x = mp.mpf(q), mp.mpf(x)
    return mp.fsum((h + 1) / mp.mpf(h + 2) * ((h + 2) * q + (h + 1) * x) ** h / mp.factorial(h) for h in range(m - 1))

def C_m_refined(q, x, m):
    q, x = mp.mpf(q), mp.mpf(x)
    tot = mp.mpf(0)
    for h in range(m - 1):
        best = min(((h + 2) * q + (d + 1) * x) ** d / (mp.factorial(h) / mp.factorial(h - d)) for d in range(h + 1))
        tot += (h + 1) / mp.mpf(h + 2) * best
    return tot

def check_e():
    table = {}
    for q in ("0.05", "0.10"):
        row = []
        for x in ("0", "0.001", "0.005", "0.010", "0.025", "0.050"):
            row.append(C_m(q, x, 400))   # m=400 terms: tail beyond is < 1e-40 here
        table[q] = row
        print("   C_inf(%s, x) for x=0,.001,.005,.01,.025,.05:" % q, [mp.nstr(v, 12) for v in row])
    m, n, q = 100, 19999, mp.mpf("0.05")
    x = mp.mpf(m * 2) / (n + 1)
    c100 = C_m(q, x, m); c100r = C_m_refined(q, x, m)
    ub_table = q * (1 + (m - 1) * mp.mpf("0.638") / (n + 1))
    ub_exact = q * (1 + (m - 1) * c100 / (n + 1))
    ub_ref = q * (1 + (m - 1) * c100r / (n + 1))
    print("   C_100(0.05,0.01) =", mp.nstr(c100, 15), " refined (min over d) =", mp.nstr(c100r, 15))
    print("   upper bound on worst size: table 0.638 ->", mp.nstr(ub_table, 12), "; exact C_100 ->", mp.nstr(ub_exact, 12), "; refined ->", mp.nstr(ub_ref, 12))
    lvl = q / (1 + mp.mpf("0.638") * (m - 1) / (n + 1))
    print("   corrected level from table:", mp.nstr(lvl, 15))
    # Largest level q' with q'(1 + (m-1) C_ref(q',x)/(n+1)) <= 0.05 (bisection)
    lo, hi = mp.mpf("0.0498"), mp.mpf("0.05")
    for _ in range(80):
        mid = (lo + hi) / 2
        if mid * (1 + (m - 1) * C_m_refined(mid, x, m) / (n + 1)) <= q:
            lo = mid
        else:
            hi = mid
    print("   largest level certified by the refined bound:", mp.nstr(lo, 15))
    return ub_table, ub_exact, ub_ref

if __name__ == "__main__":
    check_a()
    check_b()
    check_c()
    check_d()
    check_e()
