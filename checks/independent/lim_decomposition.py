"""Decompose the tuned bound of Lim (Theorem 17) at m=100, n=19,999, B=2, q=0.05 into its
leading term A(rho)-q and its exceptional-event term D(rho), as in the comparison section.
Own code, 30-digit arithmetic. Run: uv run --with mpmath python3 -I lim_decomposition.py
"""
from mpmath import mp, mpf, binomial, exp
mp.dps=30
m,n,B,q=100,19999,2,mpf('0.05')
tauB=mpf(B)/(n+1); kappa=mpf(B)/n
def beta(rho):
    a=rho*q; d=rho*m*tauB; s=0
    for k in range(2,m+1):
        p=min(1,(a*k+d)/m); N=m-2; tail=sum(binomial(N,j)*p**j*(1-p)**(N-j) for j in range(max(k-2,0),N+1))
        s+=(k-1)*tail
    return s
def A(rho): return q*(1+2*(m-1)*tauB*beta(rho))
def D(rho):
    t=rho-1-kappa; u=n*q*t**2/(2*B*m*(3*rho-2-2*kappa)); return q*(m-1)/(exp(u)*(exp(u)-1))
for rho in (1,2,4,6.382,8):
    r=mpf(rho); a=A(r)-q; dd=D(r) if rho>1 else float('inf')
    print(rho, 'beta',mp.nstr(beta(r),6),'A-q',mp.nstr(a,6),'D',mp.nstr(dd,6) if rho>1 else 'inf','sum',mp.nstr(a+dd,7) if rho>1 else '')
