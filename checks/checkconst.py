"""Enclose all displayed entries of C_infinity by exact rational arithmetic."""
from fractions import Fraction as F
from math import factorial
K=60
e=F(2719,1000)
assert sum(F(1,factorial(i)) for i in range(10)) + F(11,10*factorial(10)) < e
for q,rows in [(F(1,20),[618,620,628,638,669,730]),(F(1,10),[783,786,798,813,862,956])]:
    for a,u in zip([0,1,5,10,25,50],rows):
        x=F(a,1000)
        r=e*(q+x)
        tail=e**2*r**K*(1/(1-r))
        finite=sum(F(h+1,h+2)*((h+2)*q+(h+1)*x)**h/factorial(h) for h in range(K))
        assert F(u-1,1000)<finite<=finite+tail<F(u,1000)
        print(q, x, float(finite),float(tail),u)
qprime=F(1,20)/(1+F(638,1000)*F(99,20000))
print(qprime,float(qprime))
assert F(4984,100000)<=qprime<F(4985,100000)
