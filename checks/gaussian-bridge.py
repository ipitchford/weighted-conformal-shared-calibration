"""Upper bounds on E sup_{k>=1} S_k/(k+1) for standard Gaussian sums.

Run python3 gaussian-bridge.py beside gaussian-walk.py. This script imports
the integer normal and exponential enclosures, not the numerical result.
For x>0 put M=max(0,sup_k (S_k-kx)). Spitzer's identity at geometric time
followed by its limit gives M a compound Poisson law. The intensity on
y>0 is g(y)=sum_{k>=1} exp(-(y+kx)^2/(2k))/sqrt(2*pi*k^3).
Let G be its total integral and A its integral from zero to x.

P(M<=x) >= exp(-G)*(1+A+A^2/4+A^3/36). Indeed, conditional on all n
jumps being at most x they are dominated by independent uniforms on [0,x],
since g decreases. The uniform simplex has probability 1/n!. For a further
improvement at n=2, g(y)*exp(x*y) decreases too. Each jump is then dominated
by an exponential of rate x truncated to [0,x]. With t=x^2 and E=exp(t),
two such variables sum to at most x with probability E*(E-1-t)/(E-1)^2.
This replaces 1/2 for the two-jump simplex. Both arguments discard n>=4.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

helpers = run_path(str(Path(__file__).with_name("gaussian-walk.py")))
S,N,L,R,X,E18,require,ceil,series,lookup,decimal = (
    helpers[k] for k in "S N L R X E18 require ceil series lookup decimal".split()
)
require(L%N == 0 and X == 6)
require(sum(F(18**k,factorial(k)) for k in range(55))>E18)
lower,upper = lookup()


def tail_high(t):
    # t=floor(L*R*y). Convexity gives a chord upper bound on Phi(-y).
    i,r = divmod(t,R)
    if i>=L*X:
        return upper[-1]
    return ceil((R-r)*upper[i]+r*upper[i+1],R)


def bounds(j):
    # x=j/N. Truncate k at floor(36/x^2) as in gaussian-walk.py.
    # Discard the remaining nonnegative terms of A for a lower bound.
    G,A = ceil(S*19,18*E18),0
    factor = (j*(L//N)*R)**2
    err = ceil(S,16*L*L)
    for k in range(1,(X*N)**2//(j*j)+1):
        t = isqrt(factor*k)
        G += ceil(tail_high(t),k)
        i,r = divmod(t,R)
        small = lower[-1] if i==L*X else (
            ((R-r-1)*lower[i]+(r+1)*lower[i+1])//R-err)
        # A = sum [Phi(-x sqrt(k)) - Phi(-x(k+1)/sqrt(k))]/k.
        big = tail_high(isqrt(factor*(k+1)**2//k))
        A += max(0,small-big)//k
    inv = S*S//series(G,S)[1]
    common = S+A+A**3//(36*S*S)
    u = S-inv*(common+A*A//(4*S))//S
    # Improved two-jump probability, rounded down. E is scaled by S.
    el,eh = series(j*j,N*N)
    p2 = max(S//2, S*el*max(0,el-S-ceil(S*j*j,N*N))//(eh-S)**2)
    v = S-inv*(common+A*A*p2//(2*S*S))//S
    require(0<=v<=u<=S)
    return u,v


def main():
    # P(M>x) is nonincreasing in x by the original event. Left endpoint
    # sums therefore give upper bounds with no interpolation in x.
    a=b=count=0
    for start,stop,step in [(0,N//32,8),(N//32,N//8,2),(N//8,X*N,1)]:
        require((stop-start)%step==0)
        for j in range(start,stop,step):
            u,v = bounds(j) if j else (S,S)
            a += step*u
            b += step*v
            count += 1
    # The integrand is at most the survival function for sup S_k/k.
    rem = F(1,X*(E18-1))
    simple = F(a,N*S)+rem
    stronger = F(b,N*S)+rem
    print("Left endpoint intervals on [0,6]:",count)
    print("Uniform domination upper bound:",decimal(simple,True))
    print("Truncated exponential upper bound:",decimal(stronger,True))
    require(simple<F(405,1000) and stronger<F(403,1000))


if __name__=="__main__":
    main()
