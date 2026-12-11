from fractions import Fraction as F
from math import comb
from decimal import Decimal as D,getcontext
getcontext().prec=50

def size(m,q,B):
    p=[F(0)]
    for j in range(1,m+1):
        t=q*j/m
        p1=comb(m-1,j-1)*t**(j-1)*(1-t)**(m-j)
        p.append(p1*(1-q)/(1-t))
    assert sum(p)==1
    diff=[p[j]*(F(m*(j-1),j*(m-1))/q-1)*2/j for j in range(1,m+1)]
    K=[sum(diff[k:]) for k in range(m)]
    assert sum(K)==0 and K[0]==q-1
    # evaluate endpoints and midpoint of each interval, then fit a quadratic
    top=[x for x in sorted(K,reverse=True) if x>0]
    c=F(B-1,B)
    def obj(u):
        b=int(u)
        return (1-c*q*u/m)*(sum(top[:b])+(u-b)*(top[b] if b!=len(top) else 0))
    l=F(0)
    for b in range(len(top)):
        a=F(b)
        r=a+1
        x,y,z=map(obj,[a,a+F(1,2),r])
        if z>x and z>=obj(l):l=r
        A=2*(x-2*y+z); C=z-x-A
        assert A<0
        v=a-C/(2*A)
        if a<v<r and obj(v)>obj(l):l=v
    ans=(m-1)*c*obj(l)/(2*m)
    return D(ans.numerator)/D(ans.denominator),float(l)

for q in (F(1,20),F(4,5)):
    qd=D(q.numerator)/D(q.denominator)
    for B in (2,10):
        C=(1-qd)/2*(1 if q<F(1,2) else (2-2*(-qd).exp()))
        print('q,B',q,B,'limit',(1-1/D(B))*C)
        for m in [20,100,200]:
            x,u=size(m,q,B)
            print(m,round(x,10),round(x,6),u)
