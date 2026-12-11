"""Exact switch check at m=3. Python standard library only.

The two laws differ only when the limiting decoy rank equals a BH cutoff.
At equality, compare a common fair switch for all decoys against counting
all decoys. The argument for the common switch is in the manuscript.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

m, q, g, omega, zeta = 3, F(1,10), F(1,24), F(1,60), F(1,3)
t = [q*i/m for i in range(m+1)]
X = 1+omega
v0, K = F(23,450), F(22,405)
d = zeta/X


def require(ok):
    if not ok:
        raise ArithmeticError("Check failed")


def fdr(masses,decoy_band):
    # Categories 1,2,3,4 are null ranks in successive bands, 5 a decoy.
    # Band 4 is above q. Enumerate the 125 ordered triples directly.
    total = risk = F(0)
    for labels in product(range(1,6),repeat=m):
        mass = prod(masses[i-1] for i in labels)
        total += mass
        bands = [i if i<5 else decoy_band for i in labels]
        R = max([0]+[j for j in range(1,m+1) if sum(i<=j for i in bands)>=j])
        if R:
            risk += mass*sum(i<=R for i in labels)/R
    require(total==1 and 0<=risk<=1)
    return risk


def decimal(y,up=False):
    u = 10**24
    n = -((-y*u)//1) if up else y*u//1
    return f"{n//u}.{n%u:024d}"


def check(r):
    k = K/r
    lam = omega/k
    require(t[1]*(1+omega)<g<t[2]*(1+omega)-omega==v0<1-zeta)
    require(1-zeta>q and v0==t[3]*(1+K)-K)
    # Decoy (v0+kN)/(1+kN) is strictly increasing in N.
    roots = [(x-v0)/(k*(1-x)) for x in t[1:]]
    require(roots[0]<0 and roots[1]==lam and lam.denominator>1 and roots[2]==r)
    # Null CDF from inversion of the light map and the heavy uniform rank.
    def null_mass(x):
        y = x*(1+K)
        light = min(1-zeta,min(y,g)+max(0,y-g-K))
        heavy = omega*min(1,max(0,(x*(1+K+k)-g)/(K+k)))
        return (light+heavy)/X
    A1,A2,A3 = [null_mass(x) for x in t[1:]]
    require(t[1]*(1+K+k)<g<t[2]*(1+K)<g+K)
    require(t[2]*(1+K+k)<g+K+k<t[3]*(1+K+k))
    require(A1==t[1]*(1+K)/X)
    require(A2==(g+omega*(t[2]*(1+K+k)-g)/(K+k))/X)
    require(A3==(v0+omega)/X==t[2])
    masses = (A1,A2-A1,A3-A2,1-d-A3,d)
    require(min(masses)>0)
    a1,a2,a3 = A1/t[1],A2/t[2],A3/t[3]
    formula = q/2*(d**2*(a1-a3)+2*d*(A2*(a2-a3)+(A3-A2)*(a1-a3)))
    counted, missed = fdr(masses,3), fdr(masses,4)
    gap = (missed-counted)/2
    require(gap==formula and gap>0)
    # Alternating bounds for exp(-lam). Terms decrease after degree 4.
    require(0<lam<4)
    high = sum((-lam)**i/factorial(i) for i in range(81))
    low = high-lam**81/factorial(81)
    factor = gap*lam**r/factorial(r)
    require(0<factor*low<factor*high)
    print("r =",r,"kappa =",k,"Poisson mean =",lam)
    print("Decoy equality counts:",*roots)
    print("A1, A2, A3:",A1,A2,A3)
    print("Conditional FDR, counted then missed:",counted,missed)
    print("Conditional gap, formula and enumeration:",gap)
    print("Unconditional gap in [",decimal(factor*low),",",decimal(factor*high,True),"]")


if __name__=="__main__":
    for r in (6,10,11):
        check(r)
