# Exact brackets on *certificate function* roots, not physical critical T.
from fractions import Fraction as F
from math import isqrt
def root_bounds(x):
 Q=10**12;n=isqrt(x.numerator*Q*Q//x.denominator)
 return F(n,Q),F(n+1,Q)
def val(t,k,I,D,split):
 E=F(1,2)-F(7,5)*t/3-k
 assert E>=0
 if split:
  a,b=root_bounds(k);c,d=root_bounds(E/2);l=a+c;u=b+d
 else:l,u=root_bounds(k+E/2)
 return E-I*u-D*t,E-I*l-D*t
rows=[
 ('old coarse',F(37,50),F(103,400),False,[('0','.2404','.2406'),('.025','.1747','.1749'),('.05','.1114','.1116'),('.1','0','0')]),
 ('direct IR unchanged energy/entropy',F(691,1000),F(108,1000),False,[('0','.3908','.3911'),('.025','.2984','.2987'),('.05','.2119','.2122'),('.1','.0504','.0507')]),
 ('published split form with same explicit energy/entropy',F(691,1000),F(108,1000),True,[('0','.3908','.3911'),('.025','.0712','.0715'),('.05','0','0'),('.1','0','0')])]
for label,I,D,s,r in rows:
 for k,a,b in r:
  k,a,b=map(F,(k,a,b))
  if b==0:assert val(F(0),k,I,D,s)[1]<0
  else:
   assert val(a,k,I,D,s)[0]>0 and val(b,k,I,D,s)[1]<0
   # monotone decrease where a positive guarantee possible:
   # for split E-I sqrt(E/2) increasing on E>=I^2/8;
   # unsplit derivative also positive there; E<=I²/8 cannot yield positive guaranteed expression
  print(label,k,a,b)
