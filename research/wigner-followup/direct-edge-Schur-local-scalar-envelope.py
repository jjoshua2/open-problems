from fractions import Fraction as F
from math import isqrt
N=200; SCALE=10**6; H=F(14); beta=F(1,12)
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
def ceilgrid(v):return -((-v*SCALE).numerator//(-v*SCALE).denominator)
cells=[];vm=F(0);vx=F(0);fm=F(0);fi=None
for i in range(N):
 a,b=F(i,N),F(i+1,N);z=max(a,min(F(1,2),b));chi_hi=chi(a)
 base=inv23lo(F(48,5)+3*b)-F(7,600);assert base>0
 x=min(H,sqrtup(base**-3))/H
 for j in range(N):
  P=F(j+1,N);C=chi_hi*P;S=C**4
  u=120*chi_hi**2*P**3*z**2*(1-z)**2;v=C*u
  cells.append((i,j,x,C,S,u));vm=max(vm,v);vx=max(vx,v*x)
  f=u*(1+beta*x*(4*S+2+2*C))
  if f>fm:fm,fi=f,(i,j)
cm=F(0);ci=None
for i,j,x,C,S,u in cells:
 c=x*(u*(1+beta*x*(4*S+2))+2*beta*x*C**3*vm)+2*beta*C**3*x*vx
 if c>cm:cm,ci=c,(i,j)
print('max v, vx, F, C (ceil 1e-6)',*[ceilgrid(k) for k in (vm,vx,fm,cm)],'F cell',fi,'C cell',ci)
print('F*C ceil 1e-6',ceilgrid(fm*cm),'sqrt product upper',ceilgrid(sqrtup(fm*cm)))
assert fi is not None and ci is not None
