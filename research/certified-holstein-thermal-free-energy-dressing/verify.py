#!/usr/bin/env python3
"""All certificate decisions use directed fixed-point integer arithmetic.
Analytic GT/Fischer and variational arguments in README. TDL midpoint error explicit."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
D=1<<90
def check(c):
 if not c: raise RuntimeError("failed enclosure")
def ceildiv(x,d):return -((-x)//d)
class I:
 __slots__=('l','u')
 def __init__(self,x=0):
  if isinstance(x,I):self.l=x.l;self.u=x.u;return
  z=F(x)*D;self.l=z.numerator//z.denominator;self.u=ceildiv(z.numerator,z.denominator)
 @classmethod
 def raw(cls,l,u):
  a=object.__new__(cls);a.l=l;a.u=u;return a
 def __add__(a,b):
  b=I(b);return I.raw(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a):return I.raw(-a.u,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);z=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u);return I.raw(min(z)//D,ceildiv(max(z),D))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);check(b.l>0 or b.u<0)
  if b.u<0:return (-a)/(-b)
  z=(a.l*D//b.l,a.l*D//b.u,a.u*D//b.l,a.u*D//b.u)
  w=(ceildiv(a.l*D,b.l),ceildiv(a.l*D,b.u),ceildiv(a.u*D,b.l),ceildiv(a.u*D,b.u))
  return I.raw(min(z),max(w))
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  check(isinstance(n,int) and n>=0);b=I(1)
  while n:
   if n&1:b=b*a
   a=a*a;n//=2
  return b
 def sqrt(a):
  check(a.l>=0);l=isqrt(a.l*D);u=isqrt(a.u*D)
  return I.raw(l,u+(u*u<a.u*D))
 def lower(a):return F(a.l,D)
 def upper(a):return F(a.u,D)
def expand(a,r):
 r=I(r);return I.raw(a.l-r.u,a.u+r.u)
def exp_pos(x):
 # point or nonnegative interval, norm down to <=1/4.
 check(x.l>=0)
 m=0
 while x.u>D//4:x=x/2;m+=1
 s=I(1);v=I(1)
 for k in range(1,27):v=v*x/k;s=s+v
 rem=v*x/27/(1-x/28)
 s=I.raw(s.l,s.u+rem.u)
 for _ in range(m):s=s*s
 return s
def exp(a):
 a=I(a)
 if a.l>=0:return exp_pos(a)
 if a.u<=0:return 1/exp_pos(-a)
 return I.raw((1/exp_pos(I.raw(-a.l,-a.l))).l,exp_pos(I.raw(a.u,a.u)).u)
def log1_2(a):
 # [1,2] (endpoints may have interval rounding +/-1 ulp)
 u=(a-1)/(a+1);u2=u*u
 s=u;v=u
 for k in range(1,35):v=v*u2;s+=v/(2*k+1)
 # |u|<=1/3 plus tiny rounding, remainder geometric
 rem=2*v*u2/71/(1-u2)
 return expand(2*s,max(abs(rem.l),abs(rem.u))/F(D))
LN2=log1_2(I(2))
def logpt(x):
 check(x>0);k=x.bit_length()-D.bit_length()
 a=I.raw(x,x)
 if k>=0:a=a/(1<<k)
 else:a=a*(1<<(-k))
 check(a.l>=D-2 and a.u<=2*D+2)
 return log1_2(a)+k*LN2
def log(a):
 a=I(a);check(a.l>0)
 return I.raw(logpt(a.l).l,logpt(a.u).u)
def atan(x,N=45):
 a=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(N))
 b=a+(-1)**N*x**(2*N+1)/(2*N+1)
 return I.raw(I(min(a,b)).l,I(max(a,b)).u)
PI=16*atan(F(1,5))-4*atan(F(1,239))
def cos(a):
 v=I(1);s=v;z=a*a
 for j in range(1,33):v=-v*z/((2*j-1)*(2*j));s+=v
 # Lagrange/Taylor even degree 64; next nonzero term 66, bound by alternating
 rem=v*z/(65*66)
 return expand(s,F(max(abs(rem.l),abs(rem.u)),D))
def det(A):
 if not A:return F(1)
 A=[list(map(F,r)) for r in A];n=len(A);z=F(1)
 for i in range(n):
  if A[i][i]==0:
   j=next((j for j in range(i+1,n) if A[j][i]),None)
   if j is None:return F(0)
   A[i],A[j]=A[j],A[i];z=-z
  p=A[i][i];z*=p
  for j in range(i+1,n):
   r=A[j][i]/p
   for k in range(i+1,n):A[j][k]-=r*A[i][k]
 return z
def fph(T,w=F(1)):return T*log(1-exp(-w/T))
def floorgrid(x,m=10**6):z=x*m;return F(z.numerator//z.denominator,m)
def ceilgrid(x,m=10**6):return -floorgrid(-x,m)
NGRID=64
cs=[cos(PI*F(2*i+1,2*NGRID)) for i in range(NGRID)]
def lower_gt(n,g,T,mu):
 ep=g*g;ue=-2*ep
 sl=I(0);sp=I(0);sc=I(0);sd=I(0)
 for i,x in enumerate(cs):
  for j in range(i,NGRID):
   y=cs[j];e=exp((2*(x+y)+ep+mu)/T)
   l=log(1+e);p=e/(1+e)
   if i==j: sl+=l;sp+=p;sc+=p*x;sd+=p*x*y
   else:sl+=2*l;sp+=2*p;sc+=p*(x+y);sd+=2*p*x*y
 # midpoint tensor quadrature error <= pi²/(12N²) sup |d²_x| and |d²_y|
 base=PI*PI/(12*NGRID*NGRID)
 L=expand(sl/(NGRID*NGRID),F((base*(2/T+1/T**2)).u,D))
 p=expand(sp/(NGRID*NGRID),F((base*(F(1,2)/T+1/T**2)).u,D))
 R=base*(1+F(3,2)/T+1/T**2)
 c=expand(sc/(NGRID*NGRID),F(R.u,D));d=expand(sd/(NGRID*NGRID),F(R.u,D))
 # exact Loewner upper: choose every entry midpoint and add max row absolute error to diagonals
 mids=[F(z.l+z.u,2*D) for z in (p,c,d)]
 rad=[F(z.u-z.l,2*D) for z in (p,c,d)]
 delta=rad[0]+2*rad[1]+rad[2]
 P,C,B=mids;P+=delta
 M=[[P,C,C,B],[C,P,B,C],[C,B,P,C],[B,C,C,P]]
 # G is true PSD; M>=G from directed row bound; all principal determinants monotone.
 v=(exp(-ue/T)-1).upper()
 Z=F(0)
 for k in range(5):
  for S in combinations(range(4),k):
   h=det([[M[i][j] for j in S] for i in S]);check(h>=0)
   Z+=v**k*h*h
 out=fph(T)+mu*n-T*(2*L+log(Z)/4)
 # scalar Hadamard comparison with same grid (not needed to certify)
 h=fph(T)+mu*n-T*(2*L+log(1+v*p.upper()**2))
 return out.lower(),h.lower()

def free_zero_lower(n,T,mu):
 sl=I(0)
 for i,x in enumerate(cs):
  for j in range(i,NGRID):
   y=cs[j]
   l=log(1+exp((2*(x+y)+mu)/T))
   sl+=l if i==j else 2*l
 L=expand(sl/(NGRID*NGRID),F((PI*PI/(12*NGRID*NGRID)*(2/T+1/T**2)).u,D))
 return (fph(T)+mu*n-2*T*L).lower()

def atomic(n,g,T):
 ep=g*g;b=exp(2*ep/T)
 # x solves (2-n)b x²+2(1-n)x-n=0; stable positive root
 x=2*n/(2*(1-n)+(4*(1-n)**2+4*(2-n)*n*b).sqrt())
 return -T*log(1+2*x+b*x*x)+T*n*log(x)-ep*n+fph(T)

def upper_dimer(n,g,T,p2,p3,p4):
 ep=g*g;ue=-2*ep
 # all four probabilities are exact rationals and mean occupancy 2n
 p1=2*n-2*p2-3*p3-4*p4;p0=1-p1-p2-p3-p4
 ps=(p0,p1,p2,p3,p4);check(all(p>0 for p in ps))
 a=exp(-g*g*(1+exp(-1/T))/(1-exp(-1/T))) # omega=1
 R=(ue*ue+16*a*a).sqrt()
 lev=[[I(0)],[-a,-a,a,a],[I(0),I(0),I(0),I(ue),(ue-R)/2,(ue+R)/2],
      [ue-a,ue-a,ue+a,ue+a],[I(2*ue)]]
 ans=I(0)
 for p,levels in zip(ps,lev):
  z=sum(exp(-e/T) for e in levels)
  ans+=T*p*(log(p)-log(z))/2
 return (ans-ep*n+fph(T)).upper()

# Frozen grids chosen by nonrigorous screening, then certified with all exact arithmetic.
CASES = [
 (F(1,2),F(1),F(1,2),F('-3.602'),(298277,39928,32926)),
 (F(1,2),F(1),F(1),F('-3.576'),(227995,61418,19336)),
 (F(1,2),F(1),F(2),F('-4.252'),(210159,60150,10153)),
 (F(1,2),F(1),F(4),F('-6.185'),(208365,54764,6565)),
 (F(1,2),F(1),F(8),F('-10.436'),(209167,51070,5119)),
 (F(1),F(7,10),F(1,2),F('-1.035'),(436192,199225,82679)),
 (F(1),F(7,10),F(1),F('-1.002'),(346668,235899,90767)),
 (F(1),F(7,10),F(2),F('-.985'),(350444,246291,78487)),
 (F(1),F(7,10),F(4),F('-.981'),(361112,249064,70380)),
 (F(1),F(7,10),F(8),F('-.980'),(367698,249766,66386)),
]
# Audited prior ground anchors, fixed official source. Lower and upper exact fractions.
GROUND={F(1,2):(F(-5087983241,2500000000),F(-1652738103,1000000000)),
        F(1):(F(-2463543042143,10**12),F(-2177463579,10**9))}
# known exact lower K for quarter, and slightly outward half from prior audit.
KIN={F(1,2):F(-65665911,50000000),F(1):F(-81056947,50000000)}
MU0={F(1,4):F('-1.469'),F(1,2):F('-1.56'),F(1):F('-1.843'),F(2):F('-2.651'),F(4):F('-4.638'),F(8):F('-8.913')}
for n,g,T,mu,ps in CASES:
 fish,had=lower_gt(n,g,T,mu)
 lo=max(fish,had)
 at=atomic(n,g,T)
 up=upper_dimer(n,g,T,*[F(p,10**6) for p in ps])
 up=min(up,GROUND[n][1],at.upper())
 baseline=(at+KIN[n]).upper()
 check(lo>baseline and lo<=up)
 print("actual",n,"g",g,"T",T,"interval",floorgrid(lo),ceilgrid(up),
       "decimals",float(floorgrid(lo)),float(ceilgrid(up)),
       "gain-vs-atomic+K",float(lo-baseline),"Fischer-vs-Hadamard-at-same-mu",float(fish-had),"upper-improvement-vs-atomic",float(at.lower()-up),flush=True)
 f0=free_zero_lower(n,T,MU0[T] if n==F(1,2) else F(0))
 cov=ceilgrid((up+g*g*n*n-f0)/g)
 print("centered local e-ph covariance upper",n,T,cov,float(cov),"strict",cov<0,flush=True)
 if T==F(1,2):
  # spectrum ground lower and pressure interpolation at T'=2T
  L=(GROUND[n][0]+lo)/2;U=GROUND[n][1]
  baseline=(atomic(n,g,F(1,4))+KIN[n]).upper()
  check(L>baseline and L<=U)
  print("actual",n,"g",g,"T 1/4 low-T ground+GT interval",floorgrid(L),ceilgrid(U),"decimals",float(floorgrid(L)),float(ceilgrid(U)),"gain",float(L-baseline),flush=True)
  f0=free_zero_lower(n,F(1,4),MU0[F(1,4)] if n==F(1,2) else F(0))
  cov=ceilgrid((U+g*g*n*n-f0)/g)
  print("centered local e-ph covariance upper",n,F(1,4),cov,float(cov),"strict",cov<0,flush=True)
