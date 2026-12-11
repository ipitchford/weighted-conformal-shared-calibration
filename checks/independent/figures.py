"""Generate the TikZ coordinates for Figures 1 and 2 of the manuscript.

Figure 1: C(q)/(1-q) from the Borel recurrence, with Lim's conjectured value 1/2
and the value (1-e^{-q}) implied by Lim's band-filling construction.
Figure 2: band curvatures K_k at m = 100 (exact forced-count formula, rational
arithmetic) and the limits (1-q) d_k, for q = 0.05 and q = 0.8.

Writes figures-data.tex (TeX macros holding coordinate lists) and prints a summary.
Run: uv run --with mpmath python3 -I figures.py OUTDIR
"""
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path
import mpmath as mp

mp.mp.dps = 30


def borel(j, q):
    return mp.e ** (-q * j) * (q * j) ** (j - 1) / mp.factorial(j)


def d_seq(q, kmax):
    q = mp.mpf(q)
    d = [mp.mpf(-1)]
    for k in range(1, kmax + 1):
        d.append(d[-1] + 2 * borel(k, q) * (1 - (k - 1) / (q * k)))
    return d


def C_of_q(q):
    q = mp.mpf(q)
    d = mp.mpf(-1)
    s = mp.mpf(1)
    k = 0
    while True:
        k += 1
        d = d + 2 * borel(k, q) * (1 - (k - 1) / (q * k))
        if d >= 0:
            break
        s += -d
    return (1 - q) / 2 * s


def K_exact(m, q, k):
    t = lambda j: q * F(j, m)

    def p(r, j):
        if j < r:
            return F(0)
        return comb(m - r, j - r) * t(j) ** (j - r) * (1 - t(j)) ** (m - j - 1) * (1 - q)

    return 2 * sum((p(2, j) - p(1, j)) / j for j in range(k + 1, m + 1))


def main(out):
    out = Path(out)
    lines = []
    # Figure 1
    pts_C, pts_L = [], []
    N = 200
    for i in range(1, N):
        q = mp.mpf(i) / N
        r = C_of_q(q) / (1 - q)
        pts_C.append("(%.4f,%.5f)" % (q, r))
        pts_L.append("(%.4f,%.5f)" % (q, 1 - mp.e ** (-q)))
    lines.append("\\def\\FigOneC{" + " ".join(pts_C) + "}")
    lines.append("\\def\\FigOneLim{" + " ".join(pts_L) + "}")
    q2 = mp.findroot(lambda q: 2 * mp.e ** (-q) - 1 + (2 * q - 1) * mp.e ** (-2 * q), 0.82)
    lines.append("\\def\\FigOneQtwo{%.4f}" % q2)
    lines.append("\\def\\FigOneLogtwo{%.4f}" % mp.log(2))
    print("q2 =", mp.nstr(q2, 12), " C(0.8)/(0.2) =", mp.nstr(C_of_q("0.8") / mp.mpf("0.2"), 10))
    # Figure 2
    m = 100
    for tag, q, kmax in (("A", F(1, 20), 10), ("B", F(4, 5), 24)):
        Ks = [K_exact(m, q, k) for k in range(kmax + 1)]
        d = d_seq(mp.mpf(q.numerator) / q.denominator, kmax)
        lim = [(1 - mp.mpf(q.numerator) / q.denominator) * dk for dk in d]
        assert sum(K_exact(m, q, k) for k in range(m)) == 0
        lines.append("\\def\\FigTwo%sK{%s}" % (tag, ",".join("%d/%.6f" % (k, float(v)) for k, v in enumerate(Ks))))
        lines.append("\\def\\FigTwo%sL{%s}" % (tag, ",".join("%d/%.6f" % (k, float(v)) for k, v in enumerate(lim))))
        neg = [k for k, v in enumerate(Ks) if v < 0]
        print("q=%s: K_0..K_4 =" % q, [round(float(v), 6) for v in Ks[:5]], " negative bands:", neg,
              " max K:", round(float(max(Ks)), 6))
    (out / "figures-data.tex").write_text("\n".join(lines) + "\n")
    print("wrote", out / "figures-data.tex")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
