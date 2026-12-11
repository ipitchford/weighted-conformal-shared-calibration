"""Rational enclosures for the one- and two-block selection constants.

Python standard library only. Arithmetic uses integer ratios throughout.
The decimal inputs denote fixed constructions, not optimised upper bounds.
All displayed endpoints are rounded outwards using integer division.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial, isqrt


@dataclass(frozen=True)
class I:
    lo: F
    hi: F
    def __post_init__(self):
        assert isinstance(self.lo,F) and isinstance(self.hi,F)
        assert self.lo <= self.hi
    def __add__(self,other):
        other=point(other)
        return I(self.lo+other.lo,self.hi+other.hi)
    __radd__=__add__
    def __sub__(self,other):
        other=point(other)
        return I(self.lo-other.hi,self.hi-other.lo)
    def __mul__(self,other):
        other=point(other)
        assert min(self.lo,other.lo)>=0
        return I(self.lo*other.lo,self.hi*other.hi)
    __rmul__=__mul__
    def __truediv__(self,other):
        other=point(other)
        assert self.lo>=0 and other.lo>0
        return I(self.lo/other.hi,self.hi/other.lo)
    def show(self,d=14):
        s=10**d
        def render(k):
            return f'{k//s}.{k%s:0{d}d}'
        return '['+render(self.lo*s//1)+', '+render(-(-self.hi*s//1))+']'


def point(z):
    if isinstance(z,I): return z
    assert isinstance(z,(int,F))
    return I(F(z),F(z))


def root(z):
    z=point(z)
    assert z.lo>=0
    base=10**65
    lo=isqrt(z.lo*base**2//1)
    hi=isqrt(z.hi*base**2//1)+1
    assert F(lo,base)**2 <= z.lo <= z.hi < F(hi,base)**2
    return I(F(lo,base),F(hi,base))


def atan(z):
    # z positive, summands decrease. Last odd index gives lower bound.
    assert 0<z<1
    lower=sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(48))
    return I(lower,lower+z**97/97)


pi=16*atan(F(1,5))-4*atan(F(1,239)) # Machin's identity
r=root(2)
phi0=point(1)/root(2*pi)


def series(z,integrate=False):
    # Sum (-z)^k/k! or its integral after z -> z*u^2, 0<=u<=1.
    # The omitted alternating tail decreases from k=60 for these inputs.
    assert isinstance(z,F) and 0<=z<=4
    def term(k):
        return (-z)**k/(factorial(k)*(2*k+1 if integrate else 1))
    lower=sum(term(k) for k in range(60))
    return I(lower,lower+term(60))


def constants(q,a,b,t):
    # t shifts the third score by t*sqrt(B*t_1/n). q=0 evaluates
    # the continuous extension only.
    assert all(isinstance(z,F) for z in (q,a,b,t))
    assert 0<=q<1 and min(a,b,t)>=0
    A=series(t*t/4)
    Phi=F(1,2)+phi0*t*series(t*t/2,True)
    # Phi(t/sqrt(2))/sqrt(2), using (sqrt(2))^(-2)=1/2
    scaledPhi=r/4+phi0*(t/2)*series(t*t/4,True)
    J=Phi-A*scaledPhi
    assert J.lo>0
    base=phi0*(1-q)*series(1+2*q)/2
    bracket=a/2+series(q)*b*(A*(r*q/2+r*a/3+r*b/6)+J*a/2)
    improved=phi0*(1-q)*series(2*q+a+b)*bracket
    ratio=improved/base
    assert ratio.hi-ratio.lo<F(1,10**45)
    return base,improved,ratio


def report(q,a,b,t,lower):
    base,both,ratio=constants(*(F(v) for v in (q,a,b,t)))
    assert ratio.lo>F(lower)
    print(f'q={q} lambda2={a} lambda3={b} shift={t}')
    print('  one block:',base.show())
    print('  two blocks:',both.show())
    print('  coefficient ratio:',ratio.show())
    return both


if __name__=='__main__':
    print('q=0 denotes endpoint evaluation, not a positive testing level.')
    # Derivative of the ratio has the sign of a decreasing affine function
    # in q at fixed a,b,t with b>0. Check endpoints of the stated ranges.
    for q,L in [('0','1.0144'),('.05','1.017'),('.1','1.0187'),
                ('.30','1.0171'),('.50','1.0059')]:
        report(q,'.93','.34','0',L)
    report('0','.94','.375','.50','1.028')
    c05=report('.05','.94','.375','.50','1.0287')
    report('.1','.94','.375','.50','1.028')
    c10=report('.1','.925','.375','.45','1.0286')
    assert F('.06489036190243')<=c05.lo<=c05.hi<=F('.06489036190244')
    assert F('.05562157471205')<=c10.lo<=c10.hi<=F('.05562157471206')
    print('All rational comparisons passed.')
