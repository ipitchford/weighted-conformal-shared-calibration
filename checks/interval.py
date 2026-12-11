"""Finite Simes risk with a continuously distributed high-weight stratum.
Three ordered score strata: a low atom, a uniform interval, a high atom.
Raw weights (1,2,1). Q masses (A,D,L-A-D)/L. No simulation.
"""
from math import comb,lcm
from fractions import Fraction as F
from collections import defaultdict

def polynomials(rows,cap):
    """Complete homogeneous polynomials in cell forms, as sorted rank tuples.
    Discard any tuples forcing a rejection even without ordinary tests."""
    g=[defaultdict(int) for i in range(cap+1)]
    g[0][()]=1
    for row in rows: # supports are ordered
        for i in range(1,cap+1):
            for j,p in row:
                for seq,w in g[i-1].items():
                    nxt=seq+(j,) if not seq or seq[-1]<=j else tuple(sorted(seq+(j,)))
                    if all(u<v for u,v in enumerate(nxt,1)):
                        g[i][nxt]+=w*p
    return g

def conditional(a,d,n,L,A,D,m,q, check=False):
    """Return integers for the probability of rejection, conditional on a,d."""
    T=n+d
    c=n-a-d
    z=m*q.denominator
    def ceiling(x,y):return (x+y-1)//y
    J=max(ceiling(z*(a+1),q.numerator*(T+1)),
          ceiling(z*(a+2*d+2),q.numerator*(T+2)))
    if J>m:raise ValueError("grid does not cover middle stratum")
    W=L*lcm(z*(a+1),z*(c+1),2*z)
    Y=W//L*(L-D)
    y=[sum(mass*min(l*z,max(0,q.numerator*j*(T+1)-base*z))*(W//(L*l*z))
           for base,l,mass in [(0,a+1,A),(a+2*d,c+1,L-A-D)]) for j in range(m+1)]
    assert y[0]==0 and y[-1]<=Y and y==sorted(y)
    assert all(y[j]-y[j-1]==y[m]-y[m-1] for j in range(J+1,m+1))
    rows=[]
    for i in range(d+1):
        left=(a+2*i)*z
        cut=[min(2*z,max(0,q.numerator*j*(T+2)-left)) for j in range(J+1)]
        row=[(j,(cut[j]-cut[j-1])*(W//(2*z*L))*D) for j in range(1,J+1) if cut[j]>cut[j-1]]
        assert sum(p for j,p in row)==D*(W//L)
        rows.append(row)
    # Weight of m-h labelled ordinary observations above cut J and avoiding later crossings.
    suffix=[0]*(m+1)
    suffix[m]=1
    for k in range(J+1,m):suffix[k]=(Y-y[k])**(m-k-1)*(Y-y[m])
    for h in range(J):
        suffix[h]=(Y-y[J])**(m-h)-sum(comb(m-h,k-h)*(y[k]-y[J])**(k-h)*suffix[k] for k in range(J+1,m+1))
        assert 0<=suffix[h]<=(Y-y[J])**(m-h)
    # Exact ordinary prefix weights by number of labelled draws. The path
    # stays strictly under j after including all middle points through j.
    g=polynomials(rows,J-1)
    ordinary=[y[j]-y[j-1] for j in range(1,J+1)]
    def prefix(seq):
        freq=[0]*J
        for j in seq:freq[j-1]+=1
        u=[1];seen=0
        for j,(b,t) in enumerate(zip(ordinary,freq),1):
            seen+=t
            if seen>=j:return []
            if b==0: u=u[:j-seen]; continue
            u=[sum(comb(s,i)*val*b**(s-i) for i,val in enumerate(u[:s+1])) for s in range(j-seen)]
        return u
    common=lcm(*(comb(d+l,l) for l in range(J)))
    safe=0
    for l,pol in enumerate(g):
        part=[0]*(J-l)
        for seq,cnt in pol.items():
            for s,u in enumerate(prefix(seq)):
                part[s]+=u*cnt
        safe+=comb(m,l)*(common//comb(d+l,l))*sum(comb(m-l,s)*val*suffix[l+s] for s,val in enumerate(part))
    den=common*W**m
    assert 0<=safe<=den
    if check and d==0:
        from witness import numerator
        num,tot=numerator(a,d,n,L,A,D,m,q,True)
        assert (den-safe)*tot==den*num,(a,d,J,(den-safe)/den,num/tot)
    return den-safe,den

# Independent slower calculation used by interval-independent.py.
