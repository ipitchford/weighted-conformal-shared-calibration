#!/usr/bin/env python3
"""Exact Simes probabilities for a weighted example with unequal weights in one tie.

The four categories have scores (0,0,1,2), raw weights (1,2,4,1), calibration
probabilities (1,1,1,2)/5 and target probabilities (1,2,4,2)/9. All nulls hold.
The routine uses integer counts, integrating each randomiser before applying
a direct recurrence for no crossing of any Simes threshold.
"""
from collections import Counter
from math import comb, factorial, lcm
from fractions import Fraction as F

def pools(n):
    # Collect each possible sum of weights in each of the three score groups.
    weights = Counter()
    for a in range(n+1):
        for b in range(n-a+1):
            for c in range(n-a-b+1):
                d = n-a-b-c
                ways = comb(n,a) * comb(n-a,b) * comb(n-a-b,c) * 2**d
                weights[a+2*b,4*c,d] += ways
    assert sum(weights.values()) == 5**n
    return weights

def risk(m, q, samples, n):
    result = F(0)
    t0 = q.numerator
    T = q.denominator*m
    for (x,y,z), w in samples.items():
        W = x+y+z
        categories = [(1,1,0,x), (2,2,0,x), (4,4,x,y), (2,1,x+y,z)]
        scale = lcm(*(T*(group+v) for _,v,_,group in categories))
        denom = 9*scale
        cuts = []
        for k in range(1,m+1):
            num = 0
            for target, v, below, group in categories:
                a = t0*k*(W+v)-T*below
                b = T*(group+v)
                num += target*(scale//b)*max(0,min(a,b))
            cuts.append(num)
        # Enumerate allocations avoiding crossing k for all k.
        ways = [1]
        last = 0
        for k, cut in enumerate(cuts, 1):
            nxt = [0]*k
            for i, count in enumerate(ways):
                for j in range(i,k):
                    nxt[j] += count*comb(m-i,j-i)*(cut-last)**(j-i)
            ways, last = nxt, cut
        safe = sum(v*(denom-last)**(m-i) for i,v in enumerate(ways))
        result += w*(1-F(safe,denom**m))
    return result/(5**n)

if __name__ == '__main__':
    print('n,m,q,size,upper_bound')
    b, Delta = F(20,9), F(5,3)
    for n, batch in [(13,(3,)),(22,(3,5)),(35,(3,5,8)),(70,(4,))]:
        samples = pools(n)
        for m in batch:
            x = m*b/(n+1)
            assert x <= F(1,2)
            for q in (F(1,20), F(1,4), F(4,5), F(99,100)):
                C = sum(F(h+1,h+2)*((h+2)*q+(h+1)*x)**h/factorial(h) for h in range(m-1))
                bound = q*(1+(m-1)*Delta*C/(n+1))
                p = risk(m,q,samples,n)
                assert 0 <= p <= min(1,bound)
                print(n,m,q,float(p),float(bound),sep=',')
