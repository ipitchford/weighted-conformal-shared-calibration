"""Finite Simes risk with a continuously distributed high-weight stratum.
Three ordered score strata: a low atom, a uniform interval, a high atom.
Raw weights (1,2,1). Q masses (A,D,L-A-D)/L. No simulation.
"""
from math import comb,lcm
from fractions import Fraction as F
from collections import defaultdict

def prefix_weights(rows,ordinary,DW):
    """Unnormalised middle cell weights and ordinary labelled masses.
    Assumes at most one straddling cell per boundary, at most two bands per cell.
    Each row has weight DW. A state (l,s) counts l middle and s ordinary draws.
    At start of j, includes any middle draws carried from the previous cell to j.
    """
    J=len(ordinary)
    full=[0]*J
    split=[None]*J
    for row in rows:
        j=row[0][0]
        if len(row)==1:
            full[j-1]+=1
        else:
            assert len(row)==2 and row[1][0]==j+1 and split[j-1] is None
            split[j-1]=(row[0][1],row[1][1])
    old={(0,0):1}
    for j,(cells,pair,b) in enumerate(zip(full,split,ordinary),1):
        if cells:
            f=[comb(cells+i-1,i)*DW**i for i in range(j)]
            nxt=defaultdict(int)
            for (l,s),v in old.items():
                for i in range(j-l-s):
                    nxt[l+i,s]+=v*f[i]
            old=nxt
        if b:
            g=[b**i for i in range(j)]
            nxt=defaultdict(int)
            for (l,s),v in old.items():
                for i in range(j-l-s):
                    nxt[l,s+i]+=comb(s+i,i)*g[i]*v
            old=nxt
        if pair:
            # i draws in this cell, of which at most j-1-l-s in band j.
            # The rest pass at j+1. Weight is the full binomial except
            # for i=j-l-s, when all i in band j would cross too early.
            g=[DW**i for i in range(j+1)]
            cut=[g[i]-pair[0]**i for i in range(j+1)]
            nxt=defaultdict(int)
            for (l,s),v in old.items():
                for i in range(j-l-s):
                    nxt[l+i,s]+=v*g[i]
                nxt[j-s,s]+=v*cut[j-l-s]
            old=nxt
    return old


def conditional(a,d,n,L,A,D,m,q, check=False):
    """Return integers for the probability of rejection, conditional on a,d."""
    T=n+d
    c=n-a-d
    z=m*q.denominator
    def ceiling(x,y):return (x+y-1)//y
    J=max(ceiling(z*(a+1),q.numerator*(T+1)),
          ceiling(z*(a+2*d+2),q.numerator*(T+2)))
    if J>=m:raise ValueError("need at least one cut beyond the middle stratum")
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
    step=y[m]-y[m-1]
    u=[y[J]-(J-k)*step for k in range(J+1)]
    coef=[(Y-u[k])**(m-k-1)*(Y-y[m]) if k<m else 1 for k in range(J+1)]
    for h in range(J):
        suffix[h]=sum(comb(m-h,k-h)*(u[k]-y[J])**(k-h)*coef[k] for k in range(h,J+1))
        assert 0<=suffix[h]<=(Y-y[J])**(m-h)
    # Exact ordinary prefix weights by number of labelled draws. The path
    # stays strictly under j after including all middle points through j.
    ordinary=[y[j]-y[j-1] for j in range(1,J+1)]
    result=prefix_weights(rows,ordinary,D*(W//L))
    common=lcm(*(comb(d+l,l) for l in range(J)))
    safe=sum(comb(m,l)*comb(m-l,s)*(common//comb(d+l,l))*v*suffix[l+s]
             for (l,s),v in result.items())
    den=common*W**m
    assert 0<=safe<=den
    if check and d==0:
        from witness import numerator
        num,tot=numerator(a,d,n,L,A,D,m,q,True)
        assert (den-safe)*tot==den*num,(a,d,J,(den-safe)/den,num/tot)
    return den-safe,den

def enclose(A=1,D=5,L=2000,n=19999,m=100,q=F(1,20),stop=100,places=15,check=True):
    l0,l1,l2=2*A,D,2*(L-A-D)
    den=(l0+l1+l2)**n
    unit=10**30
    lower=covered=states=0
    for s in range(min(n,stop)+1):
        base=comb(n,s)*l2**(n-s)*unit
        for a in range(s+1):
            d=s-a
            mass=base*comb(s,a)*l0**a*l1**d//den
            if mass<10**10:continue
            num,tot=conditional(a,d,n,L,A,D,m,q,check)
            lower+=mass*(unit*num//tot)
            covered+=mass
            states+=1
    low=F(lower,unit**2)
    high=low+1-F(covered,unit)+F(1,unit)
    print('n, m, B, q, Q masses, states:',n,m,2,q,(F(A,L),F(D,L),F(L-A-D,L)), states)
    print('enclosure in multiples of 10^(-%s):'%places,low*10**places//1,high*10**places//1+1,flush=True)
    return low,high
if __name__=='__main__':
    enclose()

    enclose(q=F(4984,100000))
    enclose(q=F(49918,1000000))
