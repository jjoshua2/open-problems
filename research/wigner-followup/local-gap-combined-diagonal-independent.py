from fractions import Fraction as F
from math import isqrt
N=200;D=10**6
# independent algebra: chi(s)=(1-s)^3(1+3s+6s^2)
chi=lambda x:(1-x)**3*(1+3*x+6*x*x)
def cube_floor(x):
 n=x.numerator//x.denominator;l=0;h=1<<((n.bit_length()+2)//3)
 while l<h:
  m=(l+h+1)//2
  if m**3<=n:l=m
  else:h=m-1
 return l
def sqrtupper(x):
 n=x*D*D;k=isqrt(n.numerator//n.denominator)
 return F(k+1,D)
def ceiling(x):return -((-x*D).numerator//(-x*D).denominator)
M=[F(0)]*6;ix=[None]*6
for i in range(N):
 a,b=F(i,N),F(i+1,N)
 x,y=chi(b),chi(a)
 z=min(max(F(1,2),a),b)
 q0=120*(z*(1-z)*y)**2
 Y=F(48,5)+3*b
 base=F(cube_floor(Y**-2*D**3),D)-F(7,600)
 assert base>0
 cap=min(F(14),sqrtupper(base**-3))
 rel=sqrtupper((cap/14)**3)
 for j in range(N):
  p0,p1=F(j,N),F(j+1,N)
  U,V=x*p0,y*p1
  q=q0*p1**3
  diag=max(1-2*U**4,2*V**4-1)
  vals=[q,q*V,q*(1-U**4),q*V**4,q*diag,q*diag*rel]
  for k,v in enumerate(vals):
   if v>M[k]:M[k]=v;ix[k]=(i,j,cap)
assert [ceiling(v) for v in M]==[3788333,3195487,2605657,2298236,2037952,1602686]
print([ceiling(v) for v in M],ix[4],ix[5])
