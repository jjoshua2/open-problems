from fractions import Fraction as F
from math import isqrt
N=200;SCALE=10**6;H=F(14)
def chi(s):return 1-10*s**3+15*s**4-6*s**5
def cbrt(n):
 a=0;b=1<<((n.bit_length()+2)//3+1)
 while b-a>1:
  m=(a+b)//2
  if m**3<=n:a=m
  else:b=m
 return a
def inv23lo(y):
 q=y**-2*SCALE**3;k=cbrt(q.numerator//q.denominator);return F(k,SCALE)
def sqrtup(q):
 v=q*SCALE**2;k=isqrt(v.numerator//v.denominator);return F(k+1,SCALE)
best=F(0);idx=None;Acap=None
for i in range(N):
 a,b=F(i,N),F(i+1,N);z=max(a,min(F(1,2),b));x,y=chi(b),chi(a)
 # T_w<9, d0=.1, Delta=3, r1=.5, epsilon²=a²*.01<7/600.
 base=inv23lo(F(48,5)+3*b)-F(7,600)
 assert base>0
 A=min(H,sqrtup(base**-3))
 rel=sqrtup((A/H)**3)
 for j in range(N):
  p0,p1=F(j,N),F(j+1,N);S0=(x*p0)**4;S1=(y*p1)**4
  q=120*y*y*p1**3*z*z*(1-z)**2
  v=q*max(abs(1-2*S0),abs(1-2*S1))*rel
  if v>best:best=v;idx=(i,j);Acap=A
assert best<F(17,10)
print('local diagonal normalized upper ceil 1e-6',-((-best*10**6).numerator//(-best*10**6).denominator),'cell',idx,'local A cap',str(Acap),'exact',str(best))
