from fractions import Fraction as F
from itertools import product,combinations
from math import factorial,isqrt
import sys
sys.set_int_max_str_digits(0)
def at(x,n):
 t=x;z=F(0)
 for k in range(n):
  z+=t/(2*k+1);t*=-x*x
 return sorted((z,z+t/(2*n+1)))
a,b=at(F(1,5),44);c,d=at(F(1,239),22);p0=16*a-4*d;p1=16*b-4*c
S=10**32;pl=F(p0.numerator*S//p0.denominator,S);ph=F(-(-p1.numerator*S//p1.denominator),S)
def expneg_hi(x):
 # lower exp from finite positive Taylor, reciprocal upper.
 t=F(1);s=t
 for i in range(1,161):t*=x/i;s+=t
 return F(1,s)
def erfc_hi(q):
 # exact alternating integral at upper pi, odd partial sum is lower integral.
 x=ph*q;t=F(1);s=t
 for j in range(1,180):
  t*=(-x)/j;s+=t/(2*j+1)
 assert x<180
 rlo=F(isqrt(q*S*S),S);assert rlo*rlo<=q and rlo>0
 return 1/rlo-2*s
xi=F(-3);outside=0;count=0
for p in product(range(-4,5),repeat=3):
 q=sum(x*x for x in p)
 if not q:continue
 if q<=9:
  xi+=erfc_hi(q)+expneg_hi(pl*q)/(pl*q);count+=1
 else:outside+=1
xi+=outside*2*expneg_hi(pl*10)/(pl*10)
# infinite complement cube union, 1D two tails and whole Gaussian factors.
e1=expneg_hi(pl);r3=expneg_hi(3*pl)
all1=1+2*e1/(1-r3)
tail=3*2*expneg_hi(25*pl)/(1-expneg_hi(11*pl))*all1**2*2/pl
xi+=tail
assert xi<F('-2.837297479')
print('sphere9 exact direct xi upper grid',F(-(-xi.numerator*S//xi.denominator),S),'inside',count,'outer count',outside,'tail',float(tail))
