"""Exact finite identities and numerical checks of limits."""
import math
from fractions import Fraction as F
from math import comb
def coefficients(q):
    d=-1.0
    total=1.0
    for j in range(1,100000):
        mass=math.exp(-q*j+(j-1)*math.log(q*j)-math.lgamma(j+1))
        d+=2*mass*(1-(j-1)/(q*j))
        if d>=0:return j,(1-q)*total/2
        total-=d
    raise RuntimeError("range exceeded")

def knots(m,q):
    def p(r,j):
        x=q*j/m
        return comb(m-r,j-r)*x**(j-r)*(1-x)**(m-j-1)*(1-q) if j>=r else 0
    d=[q-1]
    for j in range(1,m+1):
        d.append(d[-1]+2*(p(1,j)-p(2,j))/j)
    assert d[-1]==sum(d)==0
    e=m
    l=[m]
    for j in range(m-1,0,-1):
        e=j+(m-j)*q*e/m
        l.append(e)
    assert sum(i*z for i,z in enumerate(d))==l[-2]-l[-1]
    return d

def optimum(m,q,B):
    values=sorted(knots(m,q)[:-1],reverse=True)
    s=F(0);I=F(0);best=F(0);length=0
    c=1-1/F(B)
    for z in values:
        if z<=0:break
        step=q/m
        r=max(F(0),min(step,((1-c*s)*z-c*I)/(2*c*z)))
        gain=(1-c*(s+r))*(I+z*r)
        if gain>best:
            best=gain
            length=s+r
        s+=step
        I+=z*step
    return (m-1)*c*best/(2*q),length

print("q,negative bands,C(q) [floating point]")
for q in (.01,.05,.1,.5,.69,.7,.8,.85,.9,.95,.99):
    j,c=coefficients(q)
    print(q,j,f'{c:.10f}')
    if q<.69:assert abs(c-(1-q)/2)<1e-12
    if q==.8:assert abs(c-.11013420717655566)<1e-12
print("m,q,B,finite leading constant per qmB/n,optimal heavy length [rational calculation]")
for m in (2,5,10,20,50,100,200):
    for q in (F(1,20),F(4,5)):
        for B in [2,10]:
            C,s=optimum(m,q,B)
            print(m,q,B,f'{float(C):.9f}',f'{float(s):.9f}')
            K=knots(m,q)
            scale=(m-1)*(1-1/F(B))/2/m
            pos=sum(max(0,x) for x in K)
            # Exact, non-asymptotic brackets: take whole bands vs drop the normaliser.
            lower=max((1-(1-1/F(B))*q*j/m)*sum(sorted(K,reverse=True)[:j]) for j in range(m+1))
            assert scale*lower<=C<=scale*pos
            if m==200: print("absolute difference from limit",abs(float(C)-(1-1/B)*coefficients(float(q))[1]))
m=100;t=F(1,2000)
K=knots(m,F(1,20))
term=F(m*(m-1),2*19999)*(1-t/2)*t*(K[1]+(K[0]+K[1])/(1-2*t))
assert F(95039,10**9)<term<F(95040,10**9)
print('Witness first-order increment',float(term))
