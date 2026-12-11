"""Exact range check for a mixed batch with an unknown fixed number of outliers.

Reference design n=19,999; m=100; B=2. The outlier score AND weight law
has density at most L relative to the inlier law. No simulated observations.
Uses only integer and rational arithmetic, including the search over d.
"""
from fractions import Fraction as F
from math import factorial

m, n, B = 100, 19999, 2
q = F(1, 20)
x = F(m*B,n+1)
Delta = B-1
assert x == F(1,100) and x <= F(1,2)


def min_count(h,Lbar):
    # Same minimum as in the manuscript. Use integer cross products to
    # compare fractions with denominators 100**d * den(Lbar)**d * (h)_d.
    up,down = 1,1
    denominator = 1
    scale = 100*Lbar.denominator
    for d in range(1,h+1):
        denominator *= scale*(h-d+1)
        numerator = (Lbar.numerator*(5*(h+2)+d+1))**d
        if numerator*down < up*denominator:
            up,down = numerator,denominator
    result = F(up,down)
    if h in (0,1,4,11,98) and Lbar in (1, F(13,11), 19):
        assert result == min((Lbar*((h+2)*q+(d+1)*x))**d
                             * factorial(h-d)/factorial(h) for d in range(h+1))
    return result


def bound(k,L):
    assert 0<=k<=m and L>=1
    if k==m:
        return F(0)
    Lbar = 1 + F(k*(L-1), m-1)
    total = sum(F(h+1,h+2)*min_count(h,Lbar) for h in range(m-1))
    return F(m-k,m)*(1+F((m-1)*Delta,n+1)*Lbar*total)


def bracket(y, places=12):
    unit=10**places
    lo=y*unit//1
    hi=-(-y*unit//1)
    def show(i):
        return f'{i//unit}.{i%unit:0{places}d}'
    return '['+show(lo)+', '+show(hi)+']'


# Theorem 6.1 table, rounding the second column upwards in x to 0.025
coarse=F(99,100)*(1+F(99,20000)*2*F(862,1000))
assert coarse < F(99845,100000)
print('L<=2, at least one outlier, table bound for FDR/q:',bracket(coarse))
vals = [bound(k,19) for k in range(1,m+1)]
assert max(vals)<F(993871,10**6)
assert vals.index(max(vals))==0 and vals.count(max(vals))==1
print('L<=19, k=1,...,100. Unique largest bound at k=1.')
print('Largest FDR/q bound:',bracket(max(vals)))
print('Largest FDR bound:',bracket(q*max(vals)))
for k in (1,2,5,10,20,40,60,80,90,99,100):
    print('k =',k,'FDR/q upper bound in',bracket(vals[k-1]))
assert bound(0,19)>1
assert F(4984259,10**8)*(1+F(99,20000)*F(638,1000)) <= q
print('k=0 requires separate all-null adjustment. 0.04984259 suffices for all k.')
