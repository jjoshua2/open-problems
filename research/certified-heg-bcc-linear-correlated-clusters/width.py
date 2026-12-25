from fractions import Fraction as F
from math import isqrt
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
p,q=at(F(1,5),24);s,t=at(F(1,239),12);pl,ph=16*p-4*t,16*q-4*s
def sq(x,S=10**14):
 l=isqrt(x.numerator*S*S//x.denominator)
 return F(l,S),F(l if F(l*l,S*S)==x else l+1,S)
a=F(97665,100000);n=11;S=sum(F(n-d,d**6)for d in range(1,n));u=a+1/a
l,h=sq(u*u+16*S/(9*ph**2*a*a))[0],sq(u*u+16*S/(9*pl**2*a*a))[1]
lo=3*u/4+(u-h)/(2*n);hi=3*u/4+(u-l)/(2*n)
assert hi<F(148076016772,10**11)
print(lo,hi,float(lo),float(hi))
