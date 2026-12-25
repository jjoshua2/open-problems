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

# Exact finite-size coefficient and inherited TDL cap arithmetic
import json
from functools import lru_cache
@lru_cache(None)
def finite_kappa(n,L):
 V=L*L;p=n*V/2;check(p.denominator==1 and L%2==0 and L>=4)
 # full square periodic dispersion, exact cosine enclosure, top p each spin
 cs=[cos(PI*F(min(2*i,2*L-2*i),L)) for i in range(L)]
 es=sorted((2*(x+y)).upper()for x in cs for y in cs)
 return 2*sum(es[-int(p):])/V
def upper_coeff(g,T,kappa):
 beta=1/T;w=F(1);x=beta*w/2
 q=exp(-2*x)
 ch=(1+q)/(1-q);sh=4*q/(1-q)**2
 # n=0 subtractions; true expressions nonnegative by positive Fourier sums
 ec=4*g*kappa/w**2*(ch-1/x)
 db=4*g*g*kappa/w**3*(3*ch+x*sh-4/x)
 rr=ch+4*g*g*kappa/w**3*(ch-x*sh)
 check(ec.u>=0 and db.u>=0 and rr.u>0)
 return tuple(ceilgrid(z.upper(),10**9)for z in (ch,ec,db,rr))
rows=[]
for n,g,As in [(F(1,2),F(1),['.234148629','.246264919','.249999711','.213035294','.050722755','.012236440']),(F(1),F(7,10),['.939162523','.976064563','.999948457','.528071358','.130623844','.032081810'])]:
 k_all=(4*(I(n/2)*(1-n/2)).sqrt()).upper()
 k32=finite_kappa(n,32)
 check(k32<=k_all)
 for T,A in zip(map(F,['.25','.5','1','2','4','8']),map(F,As)):
  c,ec,db,rr=upper_coeff(g,T,k_all);c32,ec32,db32,rr32=upper_coeff(g,T,k32)
  B=(2*g)**2*A;C=2*g*A
  row=dict(n=str(n),g=str(g),T=str(T),tdl_charge2_upper=str(A),tdl_phonon2_upper=str(B),tdl_mixed_abs_upper=str(C),tdl_correlation_sign='nonpositive',tdl_residual2='0',
    any_compatible_square_kappa_upper=str(ceilgrid(k_all,10**9)),finite_L32_kappa_upper=str(ceilgrid(k32,10**9)),free_coth_coeff_upper=str(c),any_finite_mixed_error_coeff_upper=str(ec),any_finite_phonon_subtraction_coeff_upper=str(db),any_finite_residual_coeff_upper=str(rr),L32_mixed_error_upper=str(ceilgrid(ec32/1024,10**9)),L32_phonon_subtraction_upper=str(ceilgrid(db32/1024,10**9)),L32_free_addition_upper=str(ceilgrid(c32/1024,10**9)),L32_residual2_upper=str(ceilgrid(rr32/1024,10**9)),any_finite_static_charge_gap_coeff_upper=str(ceilgrid(k_all/(3*T),10**9)),L32_static_charge_gap_upper=str(ceilgrid(k32/(3*T*1024),10**9)))
  rows.append(row)
  print(n,T,'A',float(A),'B',float(B),'|C|',float(C),'L32 epsC',float(F(row['L32_mixed_error_upper'])),'deltaB',float(F(row['L32_phonon_subtraction_upper'])),'R2',float(F(row['L32_residual2_upper'])))
check(len(rows)==12)
# Negative controls: g=0 gives no mixed/subtraction, free residual only. kappa=0 same free residual.
for T in map(F,['.25','.5','1','2','4','8']):
 c,ec,db,rr=upper_coeff(F(0),T,F(2));check(ec==db==0 and rr==c)
 c,ec,db,rr=upper_coeff(F(1),T,F(0));check(ec==db==0 and rr==c)
print("JSON",json.dumps(rows,sort_keys=True))
