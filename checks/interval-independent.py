#!/usr/bin/env python3
"""Exact check of continuous.conditional via Dirichlet quadrature.

Given d uniform middle calibrators, their d+1 spacings g have the uniform
Dirichlet law.  Conditional on g the test values are iid.  Their survival
probabilities at the m cuts interpolate linearly in g.  This check uses
neither cell occupancy polynomials nor an affine-suffix shortcut.
"""
from math import comb, factorial, lcm
from fractions import Fraction as F
from itertools import product
from collections import Counter
from interval import conditional as histogram
from continuous import conditional


def lattice(total, width):
    if width == 1:
        yield (total,)
        return
    for v in range(total + 1):
        for rest in lattice(total-v, width-1):
            yield (v,) + rest


def safe_volume(caps):
    """m! times volume of 0 <= x_1 <= ... <= x_m, x_i <= caps[i-1].

    Inclusion-exclusion over adjacent descents. A final block of r values
    with all r-1 internal adjacencies descending has volume cap^r/r!,
    where cap is its first (smallest) cap. Earlier blocks are independent.
    """
    scaled = [1]
    for h in range(1,len(caps)+1):
        scaled.append(sum((-1)**(r-1)*comb(h,r)*caps[h-r]**r*scaled[h-r]
                          for r in range(1,h+1)))
    return scaled[-1]


def independent(a,d,n,L,A,D,m,q):
    def survival(t, offset, length, total):
        return min(F(1),max(F(0), (offset+length-t*total)/length))

    # Each column corresponds to concentrating all middle score mass in
    # spacing i. Reverse the cuts and complement uniforms for the volume.
    rows = []
    for j in range(m,0,-1):
        t = q*j/m
        low = survival(t,0,a+1,n+d+1)
        high = survival(t,a+2*d,n-a-d+1,n+d+1)
        rows.append([(A*low + D*survival(t,a+2*i,2,n+d+2)
                      + (L-A-D)*high)/L for i in range(d+1)])
    scale = lcm(*(x.denominator for row in rows for x in row))
    mat = [[int(x*scale) for x in row] for row in rows]

    # Let V(g) be safe_volume at the caps mat*g. V is homogeneous of
    # degree m. The Dirichlet expectation of g**alpha is d!*prod(alpha_i!)
    # divided by (m+d)! when sum(alpha)=m. Thus sum the order-m forward
    # differences of V at zero, each of which extracts one monomial times
    # prod(alpha_i!). Combining all terms at a lattice point b of sum s
    # gives (-1)^(m-s) * binom(m+d,m-s) by the binomial series.
    moment = 0
    for s in range(1,m+1):
        subtotal = 0
        for b in lattice(s,d+1):
            caps = [sum(x*y for x,y in zip(row,b)) for row in mat]
            value = safe_volume(caps)
            assert 0 <= value <= (s*scale)**m
            subtotal += value
        moment += (-1)**(m-s)*comb(m+d,m-s)*subtotal
    return 1 - F(factorial(d)*moment, factorial(m+d)*scale**m)


def main():
    counts = Counter()
    js = set()
    for n,m,q,d in product((9,20,41), (2,3,5,6),
                            (F(1,4),F(1,2),F(4,5)), (1,2,3,4)):
        for a in sorted({0,1,n//5}):
            if a+d > n:
                continue
            end = max(F(a+1,n+d+1), F(a+2*d+2,n+d+2))
            if end > q:
                continue
            cuts = [q*j/m for j in range(1,m+1)]
            J = next(j for j,t in enumerate(cuts,1) if t>=end)
            js.add((m,J))
            inside = [sum(a+2*i < t*(n+d+2) < a+2*i+2 for t in cuts)
                      for i in range(d+1)]
            for L,A,D in [(11,2,5),(2000,1,2)]:
                args = a,d,n,L,A,D,m,q
                risk = independent(*args)
                slow = F(*histogram(*args))
                if not 0 <= risk <= 1 or slow != risk:
                    raise ArithmeticError((args,slow,risk))
                if J < m and F(2,n+d+2) < q/m:
                    found = F(*conditional(*args))
                    if found != risk:
                        raise ArithmeticError((args,found,risk))
                    counts['fast_cases'] += 1
                    counts['fast_split_cell'] += int(max(inside)>=1)
                    counts['fast_middle_at_cut'] += int(any(
                        (t*(n+d+2)-a)/2 in range(d+2) for t in cuts))
                counts['cases'] += 1
                counts['split_cell'] += int(max(inside)>=1)
                counts['multiple_cuts_one_cell'] += int(max(inside)>=2)
                counts['middle_at_cut'] += int(any((t*(n+d+2)-a)/2 in range(d+2)
                                                   for t in cuts))
                counts['J_equals_m'] += int(J==m)
                counts['single_band'] += int(J==1)
    print(dict(counts))
    print('m and J:',sorted(js))
    # Production-size conditional checks comparing two exact but distinct
    # methods for summing the middle histogram and evaluating the suffix.
    checks = 0
    for a,d in product((0,4,10,17,23), (1,4,8,13,17,21)):
        args = (a,d,19999,2000,1,5,100,F(1,20))
        fast = F(*conditional(*args))
        slow = F(*histogram(*args))
        if not 0 <= fast <= 1 or fast != slow:
            raise ArithmeticError((args,fast,slow))
        checks += 1
    print('production-size checks:',checks)
    print('PASS')


if __name__ == '__main__':
    main()
