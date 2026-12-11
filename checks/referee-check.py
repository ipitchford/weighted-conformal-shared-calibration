#!/usr/bin/env python3
"""Independent exact risk calculation for a three-score stress test.

Target masses are (1,1,2)/4, raw weights (1,2,1), hence calibration
masses (2,1,4)/7. At m=2, q=1/2, B=2 the score atoms fill the two
Simes bands and tail exactly. This model attains the optimal leading
coefficient of n^{-1}, 7/64; no finite-n optimality is assumed.
"""
from math import comb
from fractions import Fraction as F


def exact_size(n):
    risk = F(0)
    prob = 0
    for a in range(n + 1):
        for b in range(n - a + 1):
            c = n - a - b
            multiplicity = comb(n, a) * comb(n-a, b) * 2**a * 4**c
            prob += multiplicity
            W = n + b

            def G(t):
                # Probability at or below t, conditional on counts.
                low = min(1, t*(W+1)/(a+1))
                mid = min(1, max(0, (t*(W+2)-a)/(2*(b+1))))
                high = min(1, max(0, (t*(W+1)-a-2*b)/(c+1)))
                return F(1,4) * (low + mid + 2*high)

            x, y = G(F(1,4)), G(F(1,2))
            risk += multiplicity * (2*x + y**2 - 2*x*y)
    assert prob == 7**n
    risk /= prob
    assert isinstance(risk, F)
    return risk


if __name__ == '__main__':
    print('n,exact_size_as_decimal,n_times_excess,asymptotic_coefficient,finite_upper_bound')
    for n in (7,12,24,48,96,192,384):
        risk = exact_size(n)
        # Normalised weights have b=7/4, Delta=7/8, C_2=1/2.
        bound = F(1,2)*(1+F(7,16*(n+1)))
        assert F(7,2*(n+1)) <= F(1,2) and 0 <= risk <= bound
        print(n,float(risk),float(n*(risk-F(1,2))),float(F(7,64)),float(bound),sep=',')
