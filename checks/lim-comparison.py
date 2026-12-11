"""Certify two comparisons for weighted conformal Simes tests.

Uses Python's standard library only. Run as python3 lim-comparison.py.
All bounds are rational. The asserted intervals for Lim are intervals
for Lim's upper-bound formula, not confidence intervals for an error rate.

Source: R. Lim, arXiv:2611.21509v1, Theorem 17 and the beta formula in
Theorem 78. The input is m=100, n=19999, B=2, q=1/20. Substitute B for
the normalised weight bound so that both inequalities use the same data.
"""
from fractions import Fraction as F
from math import comb, factorial

M, N, B, Q = 100, 19999, 2, F(1, 20)
TAU, KAPPA = F(B, N+1), F(B, N)
D = M - 2
SCALE = 10**22


def require(test):
    if not test:
        raise ArithmeticError("Certificate failed")


def display(x, digits, up=False):
    """A decimal rounded down or, if up, rounded up."""
    base = 10**digits
    k = -((-x*base)//1) if up else (x*base)//1
    return f"{k//base}.{k%base:0{digits}d}"


def enclosure(lo, hi, digits=14):
    return "["+display(lo, digits)+", "+display(hi, digits, True)+"]"


# For rho in [3,9] no probability is clipped. At k=r+2, the success
# probability is (5k+1)rho/10000. The coefficient of p^j in the binomial
# tail at r>=1 is (-1)^(j-r) C(D,j) C(j-1,r-1) for j>=r and zero otherwise.
# This follows by expanding (1-p)^(D-i) in each mass i>=r and summing.
coefs = [1] + [
    comb(D,j)*sum((-1)**(j-r)*comb(j-1,r-1)*(r+1)*(5*(r+2)+1)**j
                  for r in range(1,j+1))
    for j in range(1,D+1)
]


def beta(rho):
    """Exact beta_m via an integer polynomial in rho/10000."""
    require(3 <= rho <= 9)
    p, d = rho.numerator, 10000*rho.denominator
    v = coefs[-1]
    den = 1
    for a in reversed(coefs[:-1]):
        den *= d
        v = v*p + a*den
    return F(v, den)


def beta_direct(rho):
    """Separate computation from the unexpanded binomial masses."""
    total = F(0)
    for k in range(2,M+1):
        prob = min(F(1), rho*(Q*k/M+TAU))
        p, d = prob.numerator, prob.denominator
        total += F((k-1)*sum(comb(D,i)*p**i*(d-p)**(D-i)
                             for i in range(k-2,D+1)), d**D)
    return total


def exp_bounds(a):
    """Outward rounding of each Taylor term in units of 1/SCALE.

    The remaining series from term 54 has successive ratios <= a/55.
    """
    require(0 <= a <= 7)
    p, d = a.numerator, a.denominator
    lo = hi = total_lo = total_hi = SCALE
    for j in range(1,55):
        lo = lo*p//(d*j)
        hi = (hi*p+d*j-1)//(d*j)
        if j < 54:
            total_lo += lo
            total_hi += hi
    total_hi += (hi*55*d + (55*d-p)-1)//(55*d-p)
    return F(total_lo,SCALE), F(total_hi,SCALE)


def increasing(rho):
    return Q*(1 + 2*(M-1)*TAU*beta(rho))


def decreasing_bounds(rho):
    a = N*Q*(rho-1-KAPPA)**2/(2*B*M*(3*rho-2-2*KAPPA))
    el, eh = exp_bounds(a)
    require(el > 1)
    return Q*(M-1)/(eh*(eh-1)), Q*(M-1)/(el*(el-1))


def lim():
    # The first summand increases by monotonicity of binomial tails, even
    # with clipping. The second decreases because a is proportional to
    # t^2/(3t+1+kappa), with t=rho-1-kappa>0, and e^a(e^a-1) increases.
    for rho in [F(3), F(319,50), F(3191,500), F(9)]:
        require(beta(rho) == beta_direct(rho))
    print("Lim (2026), Theorem 17 with Theorem 78, Bbar <= B = 2")
    for rho in [F(319,50), F(3191,500)]:
        inc = increasing(rho)
        dl, du = decreasing_bounds(rho)
        print("rho =",display(rho,3),"bound",enclosure(inc+dl,inc+du,17))
    lower, upper = F(5729236,10**8), F(5729237,10**8)
    require(inc+du < upper)
    # The half-lines below 3 and above 9 follow from monotonicity alone.
    require(Q+decreasing_bounds(F(3))[0] > lower)
    require(increasing(F(9)) > lower)
    # For any [l,r] the sum is at least increasing(l)+decreasing(r).
    # A finite cover with that lower bound suffices. No convexity assumed.
    stack = [(F(3), F(9), increasing(F(3)), decreasing_bounds(F(9))[0], 0)]
    leaves = deepest = 0
    while stack:
        l, r, left, right, depth = stack.pop()
        if left+right > lower:
            leaves += 1
            deepest = max(deepest,depth)
            continue
        require(depth < 30)
        mid = (l+r)/2
        stack.append((l,mid,left,decreasing_bounds(mid)[0],depth+1))
        stack.append((mid,r,increasing(mid),right,depth+1))
    print("Certified partition of [3,9]:",leaves,"leaves, maximum depth",deepest)
    print("Infimum over all rho > 1+B/n:",enclosure(lower,upper,8))
    require(Q*(1+M*(M-1)**2*TAU)>1)


def constant(q,x=F(0)):
    # The tail starting at h=80 is at most e^2 z^80/(1-z) with
    # z=e(q+x), by h! >= (h/e)^h and (1+2/h)^h <= e^2.
    e = F(2719,1000)
    require(exp_bounds(F(1))[1] < e)
    z = e*(q+x)
    require(0 < z < 1)
    c = sum(F(h+1,h+2)*((h+2)*q+(h+1)*x)**h/factorial(h) for h in range(80))
    return c, c+e**2*z**80/(1-z)


def constants():
    print("Smaller levels: q, C_infty(q,0), C_infty(q,0)/C(q)")
    for q in (F(1,1000),F(1,100),F(1,20),F(1,10)):
        lo, hi = constant(q)
        sharp = (1-q)/2
        # Independent cross-check by inverting T exp(-T)=q on [0,1].
        # T is the rooted-tree series. For G(T) = exp(2T)(1+T)/(2(1-T)),
        # G increases on [0,1). At the root, G(T)=C_infty(q,0).
        l, r = F(0),F(1)
        for _ in range(55):
            t = (l+r)/2
            el, eh = exp_bounds(t)
            if t < q*el:
                l = t
            elif t > q*eh:
                r = t
            else:
                raise ArithmeticError("Increase precision")
        gl = exp_bounds(2*l)[0]*(1+l)/(2*(1-l))
        gr = exp_bounds(2*r)[1]*(1+r)/(2*(1-r))
        require(gl <= hi and lo <= gr and gr-gl < F(1,10**14))
        print(display(q,3),enclosure(lo,hi),enclosure(lo/sharp,hi/sharp))
    x = M*TAU
    lo, hi = constant(Q,x)
    rounded = F(638,1000)
    require(x == F(1,100) and hi < rounded)
    bound = Q*(1+F((M-1)*(B-1),N+1)*rounded)
    require(bound == F(50157905,10**9))
    print("C_infty(0.05,0.01)",enclosure(lo,hi))
    print("Bound using the table entry 0.638:",display(bound,9))


if __name__ == "__main__":
    lim()
    constants()
