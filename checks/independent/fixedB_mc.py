"""Monte Carlo of the limiting Poisson-Gaussian experiment behind Proposition pr:fixedB.
Independent check of the limit c(q)(1-g0)/sqrt(1+g0). Usage: python3 fixedB_mc.py
Gaussian ranks: Z1=sqrt(g0)G1, Z2=Z1+G2, Zk=Z2+sqrt(g0)(G3+...+Gk). Null counts N_i ~ Pois(q) per band,
one decoy block D ~ Pois(1) that passes t_k for k>=3 and passes t_2 iff Z2>=0. One report forced to zero.
R = largest k with (number of reports <= t_k) >= k. Estimates E[Z_R/R]."""
import numpy as np, math
rng = np.random.default_rng(20261211)
K = 40
def run(q, g0, reps=8_000_000, chunk=400_000):
    tot = tot2 = 0.0; N = 0
    for _ in range(reps // chunk):
        G = rng.standard_normal((chunk, K))
        inc = np.sqrt(g0) * G; inc[:, 1] = G[:, 1]
        Z = np.cumsum(inc, axis=1)                  # Z[:, k-1] = Z_k
        Nn = rng.poisson(q, (chunk, K)); D = rng.poisson(1.0, chunk)
        cnt = 1 + np.cumsum(Nn, axis=1)             # forced zero plus nulls through band k
        dec = np.zeros((chunk, K)); dec[:, 2:] = D[:, None]
        dec[:, 1] = D * (Z[:, 1] >= 0)
        cnt = cnt + dec
        ks = np.arange(1, K + 1)
        feas = cnt >= ks
        R = K - np.argmax(feas[:, ::-1], axis=1)    # last feasible rank (rank 1 always feasible)
        val = Z[np.arange(chunk), R - 1] / R
        tot += val.sum(); tot2 += (val * val).sum(); N += chunk
    mu = tot / N; se = math.sqrt(tot2 / N - mu * mu) / math.sqrt(N)
    return mu, se
for q, g0 in [(0.1, 0.0), (0.1, 0.5), (0.3, 0.25)]:
    c = (1 - q) * math.exp(-1 - 2 * q) / (2 * math.sqrt(2 * math.pi))
    pred = c * (1 - g0) / math.sqrt(1 + g0)
    mu, se = run(q, g0)
    print("q=%.2f g0=%.2f  MC %.5f +- %.5f (1 s.e.)  formula %.5f  z=%.2f" % (q, g0, mu, se, pred, (mu - pred) / se), flush=True)
