"""Independent rational entire-series Fourier checks, extended range and sign."""
from multi_ball import V,cast,ball,eta,active_base
from fractions import Fraction as Q
import numpy as np
def ref(x):
 term=Q(1);acc=term;z=x*x
 for j in range(1,161):
  term=term*z/Q(2*j*(2*j+3));acc+=(-1)**j*term
 assert z<Q(322*325)
 rem=term*z/Q(322*325)
 return acc-rem,acc
xs=sorted(set([Q(i,2) for i in range(161)]+[Q('1.099999'),Q('1.1'),Q('1.100001'),Q('0.0000001')]))
for x in xs:
 z=cast(x);p=ball(V([z.l],[z.h]));lo,hi=ref(x)
 assert Q.from_float(float(p.l[0]))<=lo<=hi<=Q.from_float(float(p.h[0])),('ball',x)
# independent positive rational mixture series at representative q, λ; verify sign preserved.
neg=0
for scale in [Q(9,10),Q(1),Q(2),Q(5,2),Q(3)]:
 for x in (Q(1),Q(4),Q(10),Q(15),Q(20),Q(25),Q(30)):
  z=cast(x);a=eta(V([z.l],[z.h]),scale);lo=Q(0);hi=Q(0)
  for r,w in active_base:
   l,h=ref(x*r*scale);lo+=w*l;hi+=w*h
  assert Q.from_float(float(a.l[0]))<=lo<=hi<=Q.from_float(float(a.h[0]))
  if hi<0:neg+=1;assert a.h[0]<0
print(len(xs),'rational ball Fourier interval controls passed; 35 mixture controls,',neg,'strictly negative Fourier transforms preserved')
