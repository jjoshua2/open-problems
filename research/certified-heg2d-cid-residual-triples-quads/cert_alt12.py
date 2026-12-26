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

# Independent alpha=2 split; general planar erfc(z) real and reciprocal kernel.
from pathlib import Path
def erfc_z(z,x):
    if x.l>=40:return I(0,(expm(I(40))/(sqrt(PI)*z)).h)
    def inte(t):
        term=v=Q(1)
        for j in range(1,201):
            term*=-t/j;v+=term/(2*j+1)
        rem=-term*t/201/403
        assert t<201 and rem<0
        return I(v+rem,v)
    return 1-2*z/sqrt(PI)*I(inte(x.h).l,inte(x.l).h)
alpha=I(2);beta=PI/alpha
xi=-2*alpha/sqrt(PI)-2*sqrt(PI)/alpha
sh=Counter(sum(x*x for x in p) for p in it.product(range(-3,4),repeat=2) if any(p))
for s,m in sh.items():
    for z in (alpha,beta):
        xi+=m*erfc_z(z*sqrt(s),z*z*s)/sqrt(s)
# tails erfc(z)≤exp(−z²)/(sqrt(pi) z), z=c|n|. n²≥16 outside.
for z in (alpha,beta):
    t=z*z
    w=expm(t)
    U=2*2*expm(16*t)/(1-expm(9*t))*(1+2*w/(1-expm(3*t)))
    xi+=I(0,(U/(sqrt(PI)*z)).h)
assert Q('-3.900264921')<xi.l<xi.h<Q('-3.900264919')
def certify(filename,N,rs):
    N=int(N);rs=Q(rs)
    dim,Z,T=map(int,Path(filename).read_text().splitlines()[0].split());T=Q(T,Z)
    V=sum((Q(int(a),Z)/sqrt(int(s)) for s,a in (l.split() for l in Path(filename).read_text().splitlines()[1:])),I(0))
    L=sqrt(PI*N)*rs
    E=(2*PI*PI*T/(L*L)+V/L)/N+xi/(2*L)
    d=10**12;lo=Q((E.l*d).__floor__(),d);hi=Q((E.h*d).__ceil__(),d)
    print("square planar Madelung interval",float(xi.l),float(xi.h))
    print("EXACT",N,str(rs),dim,str(lo),str(hi),float(lo),float(hi))
if len(sys.argv)==4:certify(*sys.argv[1:])
else:
    for N,tags in [(18,("0.1","0.5","1","2")),(26,("0.1","0.5","1")),(42,("0.1","0.5","1"))]:
        for rs in tags:certify(f"n{N}_c64/contraction{rs}.txt",N,rs)
