"""Rational upper certificate for the i.i.d. mixed rank cap.
The only elementary constants needed are pi>3.14159 and e>2.71828.
Their lower bounds are checked via Machin's identity and Taylor's series.
No third-party packages are used.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from functools import lru_cache

def arctan(u, terms):
    return sum((-1)**j*u**(2*j+1)/(2*j+1) for j in range(terms))

pi_lo=F(314159,100000)
e_lo=F(271828,100000)
assert 16*arctan(F(1,5),6)-4*arctan(F(1,239),3)>pi_lo
assert sum(F(1,factorial(j)) for j in range(11))>e_lo

def root(u,up):
    scale=10**14
    return F(isqrt(u.numerator*scale**2//u.denominator)+int(up),scale)

@lru_cache(None)
def f(u,up):
    return root(u*(1-u),up)

@lru_cache(None)
def theta(u,up):
    assert 0 <=u<=F(1,2)
    N=40
    poly=sum(F(comb(2*j,j),4**j*(2*j+1))*u**j for j in range(N))
    return root(u,up)*(poly+(u**N/(1-u) if up else 0))

def upper(K):
    a=F(1,K+1)
    c=f(a,1)+theta(a,1)
    for k in range(2,K+1):
        p=F((k-1)**(k-1),factorial(k-1))/e_lo**(k-1)
        r=F(1,k)
        l=r-a
        term=(f(l,1)+f(r,1)-f(a,0)-theta(l,0)+theta(r,1)-theta(a,0))/2
        assert term>0
        c+=p*term
    return c/root(2*pi_lo,0)

if __name__=='__main__':
    bound=upper(13)
    assert bound<F(331907,1000000)<F(332,1000)<F(1,3)
    print('K=13. Upper bound, rounded up to 8 decimals:', (bound*10**8).__ceil__(), 'x 10^-8')
