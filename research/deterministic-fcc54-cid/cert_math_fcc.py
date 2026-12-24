import sys,itertools as it,json
from fractions import Fraction as Q
from collections import Counter
from math import isqrt
# elementary exact interval arithmetic
class I:
    def __init__(self,l,h=None):
        self.l,self.h=Q(l),Q(l if h is None else h); assert self.l<=self.h
    def __add__(self,b):b=cast(b);return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,b):return self+(-cast(b))
    def __rsub__(self,b):return cast(b)+(-self)
    def __mul__(self,b):
        b=cast(b);v=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=cast(b);assert b.l*b.h>0;return self*I(1/b.h,1/b.l)
    def __rtruediv__(self,b):return cast(b)/self
def cast(b):return b if isinstance(b,I) else I(b)
def atan(n,m):
    a=sum(((-1)**i*Q(1,n**(2*i+1)*(2*i+1)) for i in range(m)),Q())
    b=a+(-1)**m*Q(1,n**(2*m+1)*(2*m+1));return I(min(a,b),max(a,b))
PI=I(Q("3.14159265358979323846264338327950288"),Q("3.14159265358979323846264338327950289"))
exactpi=16*atan(5,40)-4*atan(239,16)
assert PI.l<exactpi.l<exactpi.h<PI.h
def sqrt(s):
    s=cast(s);a=10**38
    def lo(q):return Q(isqrt(q.numerator*a*a//q.denominator),a)
    return I(lo(s.l),lo(s.h)+Q(1,a))
def cbrt(q):
    q=cast(q); d=10**38
    def lower(x):
        x=x*d**3
        lo=0;hi=2**((x.numerator.bit_length()-x.denominator.bit_length()+5)//3+2)
        while hi-lo>1:
            m=(hi+lo)//2
            if m*m*m<=x:lo=m
            else:hi=m
        return Q(lo,d)
    return I(lower(q.l),lower(q.h)+Q(1,d))
def expm(x):
    # exp(-x) via reciprocal of positive Taylor series, explicit tail.
    x=cast(x)
    def e(t):
        s=Q(1);u=Q(1)
        for j in range(1,151):
            u*=t/j;s+=u
        tail=u*t/151/(1-t/152)
        return I(s,s+tail)
    return I(1/e(x.h).h,1/e(x.l).l)
def erfpart(s):
    # erf(sqrt(pi*s)) = 2 sqrt(s) integral_0^1 exp(-pi*s*u^2)du.
    def part(x):
        term=Q(1);sum_=Q(1)
        for j in range(1,151):
            term*=-x/j;sum_+=term/(2*j+1)
        rem=term*(-x)/151/303
        return I(sum_+rem,sum_)
    # integral monotonically decreasing in x
    return 2*sqrt(s)*I(part(s*PI.h).l,part(s*PI.l).h)

# Primitive fcc A rows [0,1/2,1/2], [1/2,0,1/2], [1/2,1/2,0].
# Volume 1/4, reciprocal B rows [-1,1,1], [1,-1,1], [1,1,-1].
# Ewald splitting alpha=sqrt(2*pi).
ar=Counter();bg=Counter()
for x,y,z in it.product(range(-3,4),repeat=3):
    if not (x or y or z):continue
    ar[Q((x+y)**2+(y+z)**2+(z+x)**2,4)]+=1
    bg[(-x+y+z)**2+(x-y+z)**2+(x+y-z)**2]+=1
def safe_expm(x):
    x=cast(x)
    if x.l>=40:return I(0,expm(I(40)).h)
    return expm(x)
# For large erf argument use Mills upper and nonnegative lower.
def safe_erfc(s):
    if s>12:return I(0,(safe_expm(PI*s)/(PI*sqrt(s))).h)
    return 1-erfpart(s)
xi=-2*sqrt(2)-2
for R2,count in ar.items():
    xi+=count*safe_erfc(2*R2)/sqrt(R2)
for G2,count in bg.items():
    xi+=count*4*safe_expm(PI*Q(G2,2))/(PI*G2)
# Both real and reciprocal added terms for omitted max-norm >=4 are bounded
# by constant times exp(-pi |m|²/2). A singular values >=1/2; B >=1.
S=1+2*expm(PI/2)/(1-expm(3*PI/2))
tail=3*(2*expm(8*PI)/(1-expm(9*PI/2)))*S*S
xi+=I(0,((4/(PI*sqrt(2))+4/PI)*tail).h)
print("primitive fcc Madelung enclosure",float(xi.l),float(xi.h))
N=54;rs=Q(2)
f=sys.argv[1]
lines=open(f).read().splitlines()
dim,Z,T=map(int,lines[0].split());T=Q(T,Z)
V=sum((Q(int(a),Z*int(s)) for s,a in (l.split() for l in lines[1:])),Q())
L=cbrt(16*PI*N/3)*rs
E=(2*PI*PI*T/(L*L)+4*V/(PI*L))/N+xi/(2*L)
d=10**10;lo=Q((E.l*d).__floor__(),d);hi=Q((E.h*d).__ceil__(),d)
print(dim,[str(lo),str(hi)],[format(float(lo),".10f"),format(float(hi),".10f")])
