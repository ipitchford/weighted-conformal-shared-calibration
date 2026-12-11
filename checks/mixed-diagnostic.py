"""Floating-point diagnostics by routes different from the rational certificates.

Directly enumerate all consequential configurations of the first three
bands in the limiting BH problem, averaging the actual count over the two
Gaussian signs. Separately integrate bridge first passage probabilities.
No third-party dependencies. Do not use this as interval arithmetic.
"""
from itertools import product
from math import pi,sqrt,exp,erfc,factorial,fsum
s2=sqrt(2)
def phi(x): return exp(-x*x/2)/sqrt(2*pi)
def Phi(x): return erfc(-x/s2)/2

def simpson(f,a,b,N=4096):
    h=(b-a)/N
    return h/3*fsum((1 if i in (0,N) else 2 if i%2==0 else 4)*f(a+i*h)
                    for i in range(N+1))

def mixture(q,l2,l3,beta):
    # y=T/sqrt(2). G conditional on y is N(y/sqrt(2),1/2).
    # Integrate E[score * indicator(signs)], separately for ranks 1,2,3.
    moments={}
    for second,third in product((0,1),repeat=2):
        a,b=(beta/s2,12) if third else (-12,beta/s2)
        sign=2*second-1
        def integrand(y):
            prob=Phi(sign*y)
            if k==2: return phi(y)*(y*prob+sign*phi(y))/(2*s2)
            return phi(y)*(y*s2)*prob/3
        moments[second,third,1]=0.
        for k in (2,3):moments[second,third,k]=simpson(integrand,a,b)
    total=[]
    for counts in product(range(3),repeat=5):
        u,v,w,d,e=counts
        M=sum(counts)
        # With >=3 other points, rank four crosses and the last crossing
        # is independent of both Gaussian coordinates. With none the
        # contribution of rank one is zero. For M=1 or 2, the probability
        # of no crossing from four on follows by the Poisson ballot law.
        # If M=1 use P(no positive-time tie/hit)=exp(-q) P(slack one).
        if M not in (1,2):continue
        prob=(1-q)*(exp(q) if M==1 else 1)
        for mean,j in zip((q,q,q,l2,l3),counts):
            prob*=exp(-mean)*mean**j/factorial(j)
        for second,third in product((0,1),repeat=2):
            passed=[1+u, 1+u+v+second*d, 1+u+v+w+d+third*e]
            rank=max(k for k in range(1,4) if passed[k-1]>=k)
            total.append(prob*moments[second,third,rank])
    return fsum(total)

def cap(K):
    # tau_z = first bridge hit of z. For r>a, integrate
    # P(B(r)>z,tau_z<=a) in z>0 via the conditional bridge at tau_z.
    # The first-hit density is z phi(0) exp[-z^2/(2s(1-s))] /
    # (s^(3/2) sqrt(1-s)). After integrating z by parts and s=a t^2,
    # the integral becomes the smooth function below. EM_a uses the same
    # first-hit density integrated over all z and s <= a.
    a=1/(K+1)
    scale=2*sqrt(a)*phi(0)
    ans=simpson(lambda t:scale*sqrt(1-a*t*t),0,1)
    for j in range(2,K+1):
        r=1/j
        def common(t):
            s=a*t*t
            return scale/2*(sqrt(1-s)-t*sqrt(a*(r-s)/(1+s-r)))
        increment=phi(0)*sqrt(r*(1-r))-simpson(common,0,1)
        assert increment>0
        ans+=exp(1-j)*(j-1)**(j-1)/factorial(j-1)*increment
    return ans

if __name__=="__main__":
    for q,a,b,h,expected in [
        (.1,1,0,0,.05407159758478),
        (.1,.93,.34,0,.05508280975424),
        (.05,.94,.375,.5,.06489036190243),
        (.1,.925,.375,.45,.05562157471205)]:
        value=mixture(q,a,b,h)
        print('q, lambda2, lambda3, displacement',q,a,b,h,
              'direct rank integral',format(value,'.10f'))
        assert abs(value-expected)<2e-12
    v=cap(13)
    print('K=13 bridge first passage integral',format(v,'.10f'))
    assert abs(v-.3319063539)<1e-10 and v<.331907
    print('All floating-point cross-checks passed.')
