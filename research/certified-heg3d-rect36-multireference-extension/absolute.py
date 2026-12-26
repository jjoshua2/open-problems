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
 # Exact erf integral erfc(sqrt(pi*q))/sqrt(q) = q^-1/2 -2 * sum_{j>=0} (-pi*q)^j/(j!(2j+1))
 if q<=12:
  def P(x,n):return sum((-x)**j/(factorial(j)*(2*j+1))for j in range(n))
  # alternating tail from j>=180 strictly decreasing for x<=pi*12; integral is decreasing in x.
  h=P(pi.l*q,181);l=P(pi.h*q,180)
  return 1/root(q,2)-2*I(l,h)
 # Mills: 0<=erfc(sqrt(pi q))/sqrt(q)<=e^-piq/(pi q)
 return I(0,(expm(pi*q)/(pi*q)).h)
# a-scale real 3x3x2, reciprocal 1/3,1/3,1/2; alpha=sqrt(pi), volume18.
# xi=-2-1/18+real sum + recip sum/(18*pi).
# Sum finite cubes, positive tail. In both real & reciprocal r²>=|m|²/9; real pref <= 9/pi <=3, reciprocal pref <=9/(18*pi)<1.
# Combined omitted outside common cube [-18,18] can bound by4 sum exp(-pi |m|²/9).
# For |m|>=19 in coordinate, exp(-pi n²/9) geometric ratio <=exp(-39pi/9); all integers sum <=1+2 exp(-pi/9)/(1-exp(-pi/3)).
n=19;u=expm(pi/9);all1=1+2*u/(1-expm(pi/3));tail=4*3*(2*expm(pi*F(n*n,9))/(1-expm(pi*F(2*n+1,9))))*all1*all1
# Real sum smaller cube [-3,3], tail independently using real r²>=4|m|², Mills pref<=1 and alpha=pi.
n=4;allR=1+2*expm(4*pi)/(1-expm(12*pi));tailR=3*(2*expm(4*pi*n*n)/(1-expm(4*pi*(2*n+1))))*allR*allR
ar=Counter(9*x*x+9*y*y+4*z*z for x,y,z in product(range(-3,4),repeat=3)if x or y or z)
bg=Counter(F(x*x+y*y,9)+F(z*z,4)for x,y,z in product(range(-18,19),repeat=3)if x or y or z)
xi=I(-2-F(1,18))
for q,c in ar.items():xi+=c*erfc_over_r(q)
for q,c in bg.items():xi+=c*expm(pi*q)/(18*pi*q)
# tail includes both omitted reciprocal and extra conservative real outside18; plus actual real outside3 (no subtract).
xi+=I(0,tail.h+tailR.h)
print('xi(a)',str(xi.l),str(xi.h),float(xi.l),float(xi.h),'tail_hi',float(tail.h+tailR.h))
assert xi.h<0
# Directed energy for frozen contractions; no optimization in proof.
scale=root(576*pi,3)
R=json.loads(Path('witness_rows.json').read_text())
prior=json.loads(Path('prior_rows.json').read_text());source=json.loads(Path('sources.json').read_text())
P={F(r['rs']):r for r in prior}
def energy(r,rs):
 L=scale*rs;z=int(r['Z']);T=F(int(r['T']),z);V=sum(F(int(x),int(m)*z)for m,x in r['V'].items())
 return (2*pi*pi*T/(L*L)+12*V/(pi*L))/36+3*xi/L
def fixed(x,s=10**12):return [str(lo(x.l,s)),str(hi(x.h,s))]
res=[];out=[]
for r in R:
 rs=F(r['rs']);e=energy(r,rs);old=F(P[rs]['best'][0]);assert e.h<old
 res.append((r,e));out.append(dict(ch=r['ch'],count=r['count'],mode=r['mode'],rs=r['rs'],size=r['size'],energy=fixed(e),gain_lower=str(lo(old-e.h,10**12))))
for rs in (10,100):
 def find(ch,count,mode):return next(e for r,e in res if r['ch']==list(ch) and r['count']==count and r['mode']==mode and r['rs']==rs)
 main=find((1,0,1,1),16,'complete')
 controls=[find((1,0,1,1),8,'complete'),find((1,0,1,1),16,'incomplete'),find((0,0,0,0),16,'complete')]
 assert all(main.h<c.l for c in controls)
 print('rs',rs,'main',float(main.h),'strict exact improvements',[(float(c.l-main.h))for c in controls],flush=True)
selected=[r for r in R if r['ch']==[1,0,1,1]and r['count']==16 and r['mode']=='complete']
density=[]
for a in source:
 rs=F(a['rs']);assert a['sha']==P[rs]['sha'];c=[(energy(r,rs),r['rs'])for r in selected];e,w=min(c,key=lambda q:q[0].h)
 old=F(P[rs]['best'][0]);assert e.h<old;nom=F(P[rs]['nominal_best']);assert nom<e.l
 density.append(dict(id=a['id'],sha=a['sha'],rs=str(rs),witness_rs=w,U=fixed(e),prior=P[rs]['best'],gain_lower=str(lo(old-e.h,10**12)),nominal_best=str(nom)))
 print(a['id'],float(e.h),'gain',float(old-e.h),'witness',w,flush=True)
print('CONTROLS',json.dumps(out,separators=(',',':')))
print('TRANSFER',json.dumps(density,separators=(',',':')))
