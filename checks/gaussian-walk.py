"""Integer certificate for E sup_{k>=1} S_k/k, standard Gaussian increments.

Run python3 gaussian-walk.py. No third-party dependencies or floating point.
S_k is the ordinary partial sum. The Spitzer identity gives
F(x) = exp(-G(x)), G(x) = sum_{k>=1} Phi(-x sqrt(k))/k for x>0.
For this formula see Janssen & van Leeuwaarden (2007), equation (3.1),
https://doi.org/10.1214/105051606000000781, with drift parameter x.
We integrate the survival function 1-F on [0,6] and bound the upper tail.

Convexity needed for the integral bounds: put z=exp(-x*x/2). Then
H=-G'=sum_{k>=1}z^k/sqrt(2 pi k) and F''=F(H^2+H'). For each k>=2,
sum_{i=1}^{k-1} (i(k-i))^(-1/2) <= pi by integrating the convex function
(t(k-t))^(-1/2) on the disjoint unit intervals centred at i. Hence
H^2 <= z^2/(2(1-z)). Also -H' >= x/sqrt(2 pi) times the integral of
sqrt(t) z^(t+1) over [0,infinity), by summing on intervals [k-1,k].
Thus -H' >= z/x^2 >= z^2/(2(1-z)). F is concave. It extends to F(0)=0
by monotone convergence of G. Midpoint and trapezoid rules bracket the
integral of the convex survival function over each subinterval.
"""
from fractions import Fraction as F
from math import isqrt, factorial

S = 10**20                  # fixed-point scale for probabilities
N = 2048                    # finest integration half-step 1/N
L = 4096                    # Gaussian tail lookup spacing 1/L
R = 2**18                   # subdivisions within a lookup interval
X = 6                       # both cutoffs
P = 100                     # positive series, first omitted term
E18 = 60_000_000            # strict lower bound on exp(18)


def require(condition):
    if not condition:
        raise ArithmeticError("Certificate failed")


def ceil(a,b):
    return -((-a)//b)


def atan_reciprocal(d):
    # Alternating series for arctan(1/d), ending with a negative term.
    lo = sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(24))
    return lo, lo + F(1,49*d**49)


def gaussian_height():
    # Machin's formula, followed by integer square-root enclosures.
    a,b = atan_reciprocal(5)
    c,d = atan_reciprocal(239)
    pl, pu = 16*a-4*d, 16*b-4*c
    require(3 < pl < pu < 4)
    return isqrt(S*S//(2*pu)), isqrt(S*S//(2*pl))+1


def series(a,b,shift=0):
    """Return S times an enclosure of the series with first term one
    and successive term ratio a / (b*j) for shift=0, j=1,2,...
    For shift=1 use the ratio a / (b*(2*j+1)) instead.
    """
    require(0 <= a <= 36*b and shift in (0,1))
    low = high = totlo = tothi = S
    for j in range(1,P):
        d = b*((1+shift)*j+shift)
        low = low*a//d
        high = ceil(high*a,d)
        totlo += low
        tothi += high
    # Bound the series from term P by a geometric progression.
    d = b*((1+shift)*P+shift)
    return totlo, tothi+ceil(high*a,d-a)


def lookup():
    # Integral from 0 to y of exp(-t^2/2) dt equals
    # y exp(-y^2/2) sum_{j>=0} y^(2j)/(2j+1)!! by differentiation.
    c,d = gaussian_height()
    lower, upper = [],[]
    for i in range(X*L+1):
        e,f = series(i*i,2*L*L)
        l,u = series(i*i,L*L,1)
        lower.append(max(0,S//2-ceil(i*d*u,L*e)))
        upper.append(S//2-i*c*l//(L*f))
        require(0 <= lower[-1] <= upper[-1] <= S//2)
    return lower, upper


def tail_bounds(j, lower, upper):
    """Enclosure of S*(1-F(j/N)) for j>=1."""
    # Gaussian Chernoff: Phi(-y)<=exp(-y^2/2). For k0=K+1 we have
    # k0*x^2 > 36. The omitted terms of G are bounded by the term
    # exp(-k0*x^2/2)/k0 plus the integral from k0 to infinity, at most
    # exp(-18)*(1+2/36).
    K = (X*N)**2//(j*j)
    glo, ghi = 0,ceil(S*19,18*E18)
    require(L%N == 0)
    factor = (j*(L//N)*R)**2
    # Phi(-y) has second derivative y*phi(y) in [0,1/2] on y>=0.
    # Chord interpolation therefore overestimates by at most 1/(16 L^2).
    error = ceil(S,16*L*L)
    for k in range(1,K+1):
        # y=j*sqrt(k)/N. Enclose L*y to within 1/R by an integer root.
        t = isqrt(factor*k)
        i,r = divmod(t,R)
        if i == X*L:
            require(r == 0 and t*t == factor*k)
            lo,hi = lower[i],upper[i]
        else:
            # Monotonicity plus interpolation at the bounding arguments.
            lo = ((R-r-1)*lower[i]+(r+1)*lower[i+1])//R-error
            hi = ceil((R-r)*upper[i]+r*upper[i+1],R)
        glo += max(0,lo)//k
        ghi += ceil(hi,k)
    elo = series(glo,S)[0]
    ehi = series(ghi,S)[1]
    return S-ceil(S*S,elo), S-S*S//ehi


def decimal(x, up=False):
    a = 10**10
    k = ceil(x.numerator*a,x.denominator) if up else (x*a)//1
    return f"{k//a}.{k%a:010d}"


def main():
    require(sum(F(18**k,factorial(k)) for k in range(55))>E18)
    lo,hi = lookup()
    # Near the origin, G needs many terms. Use wider cells there.
    lower,upper,cells = F(0),F(0),0
    for first,last,step in [(0,N//64,8),(N//64,N//16,4),(N//16,X*N,1)]:
        require((last-first)%(2*step)==0)
        values = [(S,S) if j==0 else tail_bounds(j,lo,hi)
                  for j in range(first,last+1,step)]
        require(all(0 <= a <= b <= S for a,b in values))
        lower += F(2*step*sum(a for a,b in values[1::2]),N*S)
        upper += F(step*(sum(b for a,b in values[::2])*2-values[0][1]-values[-1][1]),N*S)
        cells += (last-first)//(2*step)
    # For x>=6, 1-F <= G <= z/(1-z). Integrate using x/6 >= 1.
    upper += F(1,X*(E18-1))
    print("Integration cells:",cells,"on [0,6]. Lookup cells:",X*L)
    print("Expected supremum of S_k/k:",decimal(lower),"< E <",decimal(upper,True))
    print("Enclosure width <",decimal(upper-lower,True))
    require(F(6087401132,10**10) < lower < upper < F(6087407485,10**10))
    require(upper-lower < F(6352,10**10))


if __name__ == "__main__":
    main()
