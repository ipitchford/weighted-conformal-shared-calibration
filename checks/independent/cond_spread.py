"""Spread, across reference samples, of the size conditional on the reference sample,
for the 100-test design (n = 19,999, q = 0.05).  Own code.
Case 1: constant weights, continuous scores.  F_D(t_k) is the 10k-th uniform order
        statistic among n draws, because (n+1) t_k = 10k is an integer.
Case 2: the three-stratum law of the worked example (weights 1,2,1;
        Q = (1,5,1994)/2000).  Calibration counts, middle spacings, then F_D.
For each simulated reference sample the conditional size is computed exactly
(forward binomial recursion over the 100 thresholds, float64).
Run: uv run --with numpy python3 -I cond_spread.py
"""
import numpy as np
from math import lgamma

m, n, q = 100, 19999, 0.05
t = q * np.arange(1, m + 1) / m
LF = np.array([lgamma(i + 1) for i in range(m + 2)])
C = np.arange(m + 1)[:, None]
CP = np.arange(m + 1)[None, :]
J = CP - C
valid = (J >= 0) & (J <= m - C)
Jc = np.where(valid, J, 0)
NC = np.where(valid, m - C, 0)
LB = np.where(valid, LF[NC] - LF[Jc] - LF[np.where(valid, NC - Jc, 0)], -np.inf)

def cond_size(x):
    """x[k-1] = F_D(t_k), k=1..m. Returns P(Simes rejects | D) for i.i.d. tests."""
    state = np.zeros(m + 1); state[0] = 1.0
    prev = 0.0
    for k in range(1, m + 1):
        p = (x[k - 1] - prev) / (1 - prev) if prev < 1 else 0.0
        p = min(max(p, 0.0), 1.0)
        if p <= 0:
            T = np.eye(m + 1)
        elif p >= 1:
            T = np.zeros((m + 1, m + 1)); T[np.arange(m + 1), m] = 1.0
        else:
            with np.errstate(invalid="ignore"):
                T = np.exp(LB + Jc * np.log(p) + (NC - Jc) * np.log1p(-p))
            T[~valid] = 0.0
        state = state @ T
        state[k:] = 0.0
        prev = x[k - 1]
    return 1.0 - state.sum()

def summary(name, s):
    s = np.asarray(s)
    print("%s: reps=%d mean=%.5f (s.e. %.5f) sd=%.5f p10=%.4f p50=%.4f p90=%.4f P(>0.06)=%.3f" % (
        name, len(s), s.mean(), s.std(ddof=1) / np.sqrt(len(s)), s.std(ddof=1),
        *np.quantile(s, [0.1, 0.5, 0.9]), (s > 0.06).mean()))

rng = np.random.default_rng(20261211)
R = 2000
# sanity: the recursion returns q for exactly uniform tests (Simes identity)
assert abs(cond_size(t) - q) < 1e-12

# Case 1
s1 = []
for _ in range(R):
    e = rng.exponential(size=n + 1)
    cs = np.cumsum(e)
    x = cs[10 * np.arange(1, m + 1) - 1] / cs[-1]
    s1.append(cond_size(x))
summary("constant weights", s1)

# Case 2: Q = (1,5,1994)/2000, weights (1,2,1); P proportional to Q/w
QL, QM, QT = 1 / 2000, 5 / 2000, 1994 / 2000
PL, PM, PT = np.array([QL, QM / 2, QT]) / (QL + QM / 2 + QT)
s2 = []
for _ in range(R):
    a, d, c = rng.multinomial(n, [PL, PM, PT])
    W = a + 2 * d + c
    uL = (a + 1) / (W + 1)
    cells = (a + 2 * np.arange(d + 2)) / (W + 2)
    lT = (a + 2 * d) / (W + 1)
    g = rng.dirichlet(np.ones(d + 1))
    def F(tt):
        low = QL * min(tt, uL) / uL
        frac = np.clip((tt - cells[:-1]) / (cells[1:] - cells[:-1]), 0, 1)
        mid = QM * float(g @ frac)
        top = QT * max(0.0, tt - lT) / (1 - lT)
        return low + mid + top
    x = np.array([F(tt) for tt in t])
    s2.append(cond_size(x))
summary("worked-example law", s2)
