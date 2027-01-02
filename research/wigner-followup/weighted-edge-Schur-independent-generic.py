from fractions import Fraction as Q
from math import isqrt
S=10**6; H=Q(14); N=200
def ceiling(y):return -((-y.numerator)//y.denominator)
def floor_cuberoot_ratio(q):
 lo=0;hi=S+1
 while lo+1<hi:
  m=(lo+hi)//2
  if m**3*q.denominator<=q.numerator:lo=m
  else:hi=m
 return lo
def upper_root(q):
 z=q*S*S;k=isqrt(z.numerator//z.denominator)
 return Q(k+int(k*k*z.denominator!=z.numerator),S)
def ch(s):return (1-s)**3*(1+3*s+6*s*s)
def scale(y):return ceiling(S*y)
def rows():
 for i in range(N):
  a,b=Q(i,N),Q(i+1,N)
  z= min(max(Q(1,2),a),b)
  cap=Q(floor_cuberoot_ratio(S**3/(Q(48,5)+3*b)**2),S)-Q(7,600)
  assert cap>0
  x=min(Q(1),upper_root(1/cap**3)/H)
  for j in range(1,N+1):
   P=Q(j,N);C=ch(a)*P
   u=120*ch(a)**2*P**3*z*z*(1-z)**2
   yield (i,j-1,x,C,u)
vm=vxm=fm=0
for i,j,x,C,u in rows():
 vm=max(vm,C*u);vxm=max(vxm,x*C*u)
 fm=max(fm,u*(1+Q(1,12)*x*(4*C**4+2+2*C)))
cm=max(x*u*(1+x*(4*C**4+2)/12)+x*x*C**3*vm/6+x*C**3*vxm/6 for i,j,x,C,u in rows())
print([scale(k) for k in (vm,vxm,fm,cm,fm*cm,upper_root(fm*cm))])
assert [scale(k) for k in (vm,vxm,fm,cm,fm*cm,upper_root(fm*cm))]==[3195487,2602875,5230172,4349100,22746539,4769334]
s=Q(3,10);x=Q(3,4);C=ch(s);u=120*C*C*s*s*(1-s)**2;v=C*u
f=u*(1+x*(4*C**4+2+2*C)/12)
c=x*u*(1+x*(4*C**4+2)/12)+x*x*C**3*v/6+x*C**3*v*x/6
const=Q(112,27)**2*Q(3793930491661609351,500000000000000000)
base=const*x*u*u;full=const*f*c
print('base x u²',x*u*u,'ratio floors',base.numerator//base.denominator,full.numerator//full.denominator)
assert base>Q(10000,49) and full>Q(10000,49)
