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
    l,h=lo(s.l),lo(s.h)+Q(1,a);assert 0<=l and l*l<=s.l<=s.h<=h*h;return I(l,h)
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
    l,h=lower(q.l),lower(q.h)+Q(1,d);assert l**3<=q.l<=q.h<=h**3;return I(l,h)
def expm(x):
    # exp(-x) via reciprocal of positive Taylor series, explicit tail.
    x=cast(x)
    def e(t):
        assert 0<=t<152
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
        assert 0<=x<151
        rem=term*(-x)/151/303
        return I(sum_+rem,sum_)
    # integral monotonically decreasing in x
    return 2*sqrt(s)*I(part(s*PI.h).l,part(s*PI.l).h)

# Cubic Ewald alpha=sqrt(pi), volume one, reciprocal integer basis.
from pathlib import Path
sh=Counter(sum(x*x for x in p) for p in it.product(range(-3,4),repeat=3) if any(p))
def safe_expm(x):
    x=cast(x)
    if x.l>=40:return I(0,expm(I(40)).h)
    return expm(x)
def safe_erfc(s):
    if s>12:return I(0,(safe_expm(PI*s)/(PI*sqrt(s))).h)
    return 1-erfpart(s)
xi=I(-3)
for s,count in sh.items():xi+=count*(safe_erfc(s)/sqrt(s)+safe_expm(PI*s)/(PI*s))
q=expm(PI)
S=1+2*q/(1-expm(3*PI))
tail=3*2*expm(16*PI)/(1-expm(9*PI))*S*S
xi+=I(0,(2*tail/PI).h)
assert Q('-2.837297480')<xi.l<xi.h<Q('-2.837297479')
N=int(sys.argv[2]);rs=Q(sys.argv[3])
dim,Z,T=map(int,Path(sys.argv[1]).read_text().splitlines()[0].split());T=Q(T,Z)
V=sum((Q(int(a),Z*int(s)) for s,a in (l.split() for l in Path(sys.argv[1]).read_text().splitlines()[1:])),Q())
L=cbrt(4*PI*N/3)*rs
E=(2*PI*PI*T/(L*L)+V/(PI*L))/N+xi/(2*L)
d=10**12;lo=Q((E.l*d).__floor__(),d);hi=Q((E.h*d).__ceil__(),d)
print("cubic Madelung interval",str(xi.l.__floor__()),float(xi.l),float(xi.h))
print("EXACT",N,str(rs),dim,str(lo),str(hi),float(lo),float(hi))
