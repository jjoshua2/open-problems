from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import factorial,isqrt
import json
from pathlib import Path
# Rational outward constants.
S=10**32
def lo(x,s=S):return F(x.numerator*s//x.denominator,s)
def hi(x,s=S):return -lo(-x,s)
class I:
 def __init__(self,a,b=None):self.l=F(a);self.h=F(a if b is None else b);assert self.l<=self.h
 def __add__(self,b):
  b=iv(b);return I(lo(self.l+b.l),hi(self.h+b.h))
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,b):return self+-iv(b)
 def __rsub__(self,b):return iv(b)+-self
 def __mul__(self,b):
  b=iv(b);v=[a*c for a in (self.l,self.h)for c in(b.l,b.h)];return I(lo(min(v)),hi(max(v)))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=iv(b);assert b.l*b.h>0;return self*I(1/b.h,1/b.l)
 def __rtruediv__(self,b):return iv(b)/self
def iv(a):return a if isinstance(a,I)else I(a)
def at(q,n):return sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(n))
pi=I(16*at(F(1,5),48)-4*at(F(1,239),49),16*at(F(1,5),49)-4*at(F(1,239),48))
def root(x,p):
 x=iv(x);assert x.l>=0
 def l(q):
  a,b=0,1
  while F(b,S)**p<=q:b*=2
  while b-a>1:
   m=(a+b)//2
   if F(m,S)**p<=q:a=m
   else:b=m
  return F(a,S),F(b,S)
 return I(l(x.l)[0],l(x.h)[1])
def ep(t):
 assert t>=0;k=0
 while t>1:t/=2;k+=1
 P=sum(t**j/factorial(j)for j in range(33))
 tail=t**33/factorial(33)/(1-t/34)
 z=I(lo(1/(P+tail)),hi(1/P))
 for _ in range(k):z=z*z
 return z
def expm(x):
 x=iv(x)
 if x.l>=80:return I(0,ep(F(80)).h)
 return I(ep(x.h).l,ep(x.l).h)
def erfc_over_r(q):
 if q<=12:
  # At a scalar endpoint x, directed recurrence, alternating Taylor tail decreases past j>=180.
  def series(x):
   term=I(1);total=I(1)
   for j in range(1,180):
    term=term*(-x)/j;total+=term/(2*j+1)
   nextterm=term*(-x)/180
   return I(total.l,(total+nextterm/361).h)
  left=series(pi.h*q);right=series(pi.l*q)
  return 1/root(q,2)-2*I(left.l,right.h)
 return I(0,(expm(pi*q)/(pi*q)).h)
# Cubic primitive unit volume, alpha=sqrt(pi).
sh=Counter(sum(z*z for z in p)for p in product(range(-4,5),repeat=3)if any(p))
xi=I(-3)
for q,c in sh.items():xi+=c*(erfc_over_r(q)+expm(pi*q)/(pi*q))
n=5;all1=1+2*expm(pi)/(1-expm(3*pi))
tail=3*(2*expm(pi*n*n)/(1-expm(pi*(2*n+1))))*all1*all1*2/pi
xi+=I(0,tail.h)
assert F('-2.837297480')<xi.l<=xi.h<F('-2.837297479')
print('exact directed cubic xi',str(xi.l),str(xi.h))
