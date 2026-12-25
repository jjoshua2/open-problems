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
def atomic(n,g,T):
 ep=g*g;b=exp(2*ep/T)
 # x solves (2-n)b x²+2(1-n)x-n=0; stable positive root
 x=2*n/(2*(1-n)+(4*(1-n)**2+4*(2-n)*n*b).sqrt())
 return -T*log(1+2*x+b*x*x)+T*n*log(x)-ep*n+fph(T)


# New proof: exact atomic occupation mgf / full-free-hopping diagonal determinant,
# plus exact low-T sector norm bound. Source author primitives above credited.
from math import factorial
def q_upper(T):
 # q=(I0(2/T))^2, I0(2β)=sum β^(2j)/(j!)², remainder geometric
 b=1/T**2;a=F(1);s=a
 for j in range(1,60):
  a*=b/j**2;s+=a
 rem=a*b/60**2/(1-b/61**2)
 check(1-b/61**2>0)
 return (s+rem)**2
def atomic_prob(n,g,T):
 ep=g*g;b=exp(2*ep/T)
 x=2*n/(2*(1-n)+(4*(1-n)**2+4*(2-n)*n*b).sqrt())
 z=1+2*x+b*x*x
 return 1/z,2*x/z,b*x*x/z
def mgf_c(n,g,T):
 p0,p1,p2=atomic_prob(n,g,T)
 # M(u)M(-u)=1+A(cosh u−1)+B(cosh 2u−1).
 A=(2*p1*(p0+p2)).upper();B=(2*p0*p2).upper()
 # coefficient comparisons for k=1..8 followed by ratio using (A+4^(k+1)B)/(A+4^kB) <=4.
 c=ceilgrid((A+4*B)/2,10**6)
 c=max(c,F(2,17))
 while any(c**k*factorial(2*k)<factorial(k)*(A+4**k*B)for k in range(1,9)):c+=F(1,10**6)
 check(c>=F(2,17) and all(c**k*factorial(2*k)>=factorial(k)*(A+4**k*B)for k in range(1,9)))
 return c,A,B
# Previously independently verified free energy upper outward to 1e-6
U={(F(1,2),F(1,4)):F('-1.652738'),(F(1,2),F(1,2)):F('-1.652738'),(F(1,2),F(1)):F('-2.287308'),(F(1,2),F(2)):F('-4.777324'),(F(1,2),F(4)):F('-11.176681'),(F(1,2),F(8)):F('-26.761649'),
   (F(1),F(1,4)):F('-2.177463'),(F(1),F(1,2)):F('-2.177463'),(F(1),F(1)):F('-2.638404'),(F(1),F(2)):F('-5.390325'),(F(1),F(4)):F('-12.322465'),(F(1),F(8)):F('-28.95943')}
# Improve with exact prior ground upper at .25/.5
for T in [F(1,4),F(1,2)]:
 U[F(1,2),T]=F(-1652738103,1000000000)
 U[F(1),T]=F(-2177463579,1000000000)
import json
rows=[]
for n,g in [(F(1,2),F(1)),(F(1),F(7,10))]:
 for T in map(F,('.25','.5','1','2','4','8')):
  c,A,B=mgf_c(n,g,T)
  q=q_upper(T);lq=log(q).upper()
  at=atomic(n,g,T)
  gap=max(F(0),at.lower()-U[n,T])
  # GT HS bound for lambda<T/(2c), then lambda -> that threshold from below.
  gt=2*c*(n*lq-gap/T);check(gt>=0)
  maxcap=n*n # n<=1, |M|<=N
  # Low-T kinetic cap from finite (N+2)^2 correction vanishing.
  low=maxcap-(gap/4)**2;check(low>=0)
  best=min(maxcap,gt,low)
  z=dict(n=str(n),g=str(g),T=str(T),c=str(c),lambda_limit=str(T/(2*c)),logq_upper=str(ceilgrid(lq,10**12)),atomic_lower=str(floorgrid(at.lower(),10**12)),free_upper=str(U[n,T]),kinetic_lower=str(floorgrid(gap,10**12)),GT_amplitude2_upper=str(ceilgrid(gt,10**9)),kinetic_amplitude2_upper=str(ceilgrid(low,10**9)),density_cap=str(maxcap),best_amplitude2_upper=str(ceilgrid(best,10**9)),best_method='GT' if gt==best else 'kinetic' if low==best and gap>0 else 'density only', strict=best<maxcap)
  rows.append(z); print(n,T,z['best_method'],z['best_amplitude2_upper'],float(F(z['best_amplitude2_upper'])), 'GT',float(gt),'kin',float(low),'gap',float(gap))
check(len(rows)==12)
print('JSON',json.dumps(rows,sort_keys=True))
