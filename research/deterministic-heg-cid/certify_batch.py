"""Exact rational Rayleigh certificates for cutoff-12 3D periodic N=14.
Usage: python certify_batch.py
Input: cut12_coefficients.json.gz, compressed JSON of exact integer coefficients.
Only standard-library modules; deterministic basis regenerated and all matrix
contraction sums evaluated as integer or Fraction. No numerical eigenvalue used.
"""
import sys,itertools as it,gzip,json
from collections import defaultdict,Counter
from fractions import Fraction as Q
from math import isqrt
data=json.load(gzip.open("cut12_coefficients.json.gz","rt"))
C=data["cutoff_squared"];assert C==12
N=14;n=7
keys=sorted(data["rows"],key=Q)
if len(sys.argv)>1: keys=[k for k in keys if k in sys.argv[1:]]
CS=[data["rows"][r] for r in keys]
B=len(CS)
assert B
def norm(p):return sum(x*x for x in p)
k=sorted([p for p in it.product(range(-isqrt(C),isqrt(C)+1),repeat=3) if norm(p)<=C],key=lambda p:(norm(p),p))
K=len(k);orb=[(s,p) for s in range(2) for p in k]
def occ(d):return [i for i in range(2*K) if (d>>i)&1]
def apply(d,i):return d^(1<<i),(-1 if (d&((1<<i)-1)).bit_count()%2 else 1)
groups=defaultdict(list)
for i,j in it.combinations(range(2*K),2):
    groups[(orb[i][0]+orb[j][0],tuple(a+b for a,b in zip(orb[i][1],orb[j][1])))].append((i,j))
gp={pair:g for g in groups.values() for pair in g}
refocc=tuple(range(n))+tuple(range(K,K+n));ref=sum(1<<i for i in refocc)
dets={ref}
for i,j in it.combinations(refocc,2):
    for a,b in gp[i,j]:
        if ((ref>>a)&1) or ((ref>>b)&1):continue
        dets.add(ref^(1<<i)^(1<<j)^(1<<a)^(1<<b))
dets=[ref]+sorted(dets-{ref});idx={d:i for i,d in enumerate(dets)}
assert len(dets)==8645 and all(len(c)==len(dets) and all(type(a) is int for a in c) for c in CS)
Z=[sum(c*c for c in cs) for cs in CS];assert min(Z)>0
T=[0]*B;V=[defaultdict(int) for _ in range(B)]
d2=[[norm(tuple(a-b for a,b in zip(p,q))) for q in k] for p in k]
def diff(i,j):return d2[i%K][j%K]
def same(i,j):return i//K==j//K
kn=[norm(p) for s,p in orb]
# Separate exact sign/momentum factors, reusable among all five vectors.
for col,det in enumerate(dets):
    o=occ(det)
    assert len(o)==N and sum(i<K for i in o)==n
    assert tuple(sum(orb[i][1][j] for i in o) for j in range(3))==(0,0,0)
    diag=[cs[col]**2 for cs in CS]
    tk=sum(kn[i] for i in o)
    for b in range(B): T[b]+=diag[b]*tk
    for i,j in it.combinations(o,2):
        if same(i,j):
            d=diff(i,j)
            for h in range(B):V[h][d]-=diag[h]
        tmp,s1=apply(det,i);tmp,s2=apply(tmp,j)
        for a,b in gp[i,j]:
            if ((tmp>>a)&1) or ((tmp>>b)&1):continue
            dd=tmp^(1<<a)^(1<<b)
            row=idx.get(dd,-1)
            if row<=col:continue
            mid,s3=apply(tmp,b);_,s4=apply(mid,a)
            d=diff(a,i) if same(a,i) and same(b,j) else 0
            e=diff(a,j) if same(a,j) and same(b,i) else 0
            if d==e:continue
            sign=2*s1*s2*s3*s4
            for h,cs in enumerate(CS):
                x=sign*cs[col]*cs[row]
                if d:V[h][d]+=x
                if e:V[h][e]-=x
    if col and col%2000==0:print("contracted",col,flush=True)
TS=[Q(t,z) for t,z in zip(T,Z)]
VS=[sum((Q(a,z*s) for s,a in v.items()),Q()) for v,z in zip(V,Z)]
print("exact dimension",len(dets),"densities",keys,flush=True)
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
    a=10**38;v=Q(isqrt(s*a*a),a);return I(v,v+Q(1,a))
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
# Unit cubic Ewald constant at alpha=sqrt(pi).
counts=Counter(norm(p) for p in it.product(range(-2,3),repeat=3) if any(p))
xi=I(-3)
for s,m in counts.items():
    erfc=1-erfpart(s)
    xi+=m*((erfc/sqrt(s))+(expm(PI*s)/(PI*s)))
# Tails of the two Ewald sums, using Mills inequality.
S=1+2*expm(PI)/(1-expm(3*PI))
tail=3*(2*expm(9*PI)/(1-expm(7*PI)))*S*S
xi+=I(0,(2*tail/PI).h)
print("Madelung enclosure",float(xi.l),float(xi.h),flush=True)
res={}
for r,T,V in zip(keys,TS,VS):
    L=cbrt(4*PI*N/3)*Q(r)
    E=(2*PI*PI*T/(L*L)+V/(PI*L))/N+xi/(2*L)
    d=10**10
    lo=Q((E.l*d).__floor__(),d);hi=Q((E.h*d).__ceil__(),d)
    res[r]={"interval":[str(lo),str(hi)],"decimal":[format(float(lo),".10f"),format(float(hi),".10f")]}
    print(r,res[r],flush=True)
print(json.dumps(res))
