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
