"""Integer bounds for benchmark sizes, without simulation or asymptotics.
The rank laws are the ones in the paper. Test masses A, D, R over L.
Raw weights are 1,2,1. P masses are proportional to 2A,D,2R.
"""
from math import comb, lcm
from fractions import Fraction as F
from decimal import Decimal, getcontext
from itertools import product
getcontext().prec=26
def decimal(x):
    return Decimal(x.numerator)/x.denominator

def numerator(a,d,n,L,A,D,m,q,full=False):
    # Grid F_j as integers on a common scale. Calibration weights sum to n+d.
    T=n+d
    blocks=[(0,a+1,T+1,A),(a,2*d+2,T+2,D),(a+2*d,n-a-d+1,T+1,L-A-D)]
    z=m*q.denominator
    W=lcm(*(l*z for _,l,_,_ in blocks))*L
    y=[sum(mass*min(l*z,max(0,q.numerator*j*total-base*z))*(W//(L*l*z))
           for base,l,total,mass in blocks) for j in range(m+1)]
    assert y[0]==0 and y[-1]<=W and y==sorted(y)
    # A_j = probability all m-j uniforms avoid the upper boundaries y_{j+i}/W
    # at ranks i=1..m-j, multiplied by W**(m-j). They must also exceed y_j/W.
    # Split the latter event by last crossing k. On the final linear
    # segment the Simes identity sums the whole recursion.
    line=m
    if not full:
        while line>0 and (line==m or y[line]-y[line-1]==y[m]-y[m-1]):
            line-=1
    safe=[0]*(m+1)
    for j in range(m,line-1,-1):
        safe[j]=1 if j==m else (W-y[j])**(m-j-1)*(W-y[m])
    for j in range(line-1,-1,-1):
        safe[j]=(W-y[j])**(m-j)-sum(comb(m-j,k-j)*(y[k]-y[j])**(k-j)*safe[k]
                                     for k in range(j+1,m+1))
    assert 0<=safe[0]<=W**m
    return W**m-safe[0],W**m

def enclose(m=100,n=19999,L=2000,A=1,D=1,q=F(1,20),stop=60):
    l0,l1,l2=2*A,D,2*(L-A-D)
    den=(l0+l1+l2)**n
    # Floor each conditional probability and each mixing mass in 10^-30 units.
    unit=10**30
    lower=covered=states=0
    for s in range(min(n,stop)+1):
        base=comb(n,s)*l2**(n-s)*unit
        for a in range(s+1):
            d=s-a
            mass=base*comb(s,a)*l0**a*l1**d//den
            num,tot=numerator(a,d,n,L,A,D,m,q)
            if s==15 and a==10:
                assert (num,tot)==numerator(a,d,n,L,A,D,m,q,True)
            lower+=mass*(unit*num//tot)
            covered+=mass
            states+=1
    # The discarded mass (including round-off of masses) has risk <=1.
    # A further 1/unit covers the conditional round-off.
    low=F(lower,unit**2)
    high=low+1-F(covered,unit)+F(1,unit)
    print('n, m, B, q, Q masses, states:',n,m,2,q,(F(A,L),F(D,L),F(L-A-D,L)), states)
    print('enclosure outward to 15 decimal places:',decimal(F(low*10**15//1,10**15)),
          decimal(F(high*10**15//1+1,10**15)))
    return low,high

if __name__=='__main__':
    enclose()
    enclose(q=F(4984,100000))

