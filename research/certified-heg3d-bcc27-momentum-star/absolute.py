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
# Primitive BCC L0 real rows (-1,1,1)/2,(1,-1,1)/2,(1,1,-1)/2, Omega0=1/2.
# Reciprocal rows (0,1,1),(1,0,1),(1,1,0). alpha=sqrt(pi). xi=-4 + sum real erfc/r + (2/pi) sum exp(-pi q²)/q².
ar=Counter(F((-x+y+z)**2+(x-y+z)**2+(x+y-z)**2,4)for x,y,z in product(range(-6,7),repeat=3)if x or y or z)
bg=Counter((y+z)**2+(x+z)**2+(x+y)**2 for x,y,z in product(range(-5,6),repeat=3)if x or y or z)
def tail(a,n,c):
 # c exp(-pi*a|m|²) prefactor bound, outside cube with one coord>=n.
 all1=1+2*expm(pi*a)/(1-expm(3*pi*a))
 return c*3*(2*expm(pi*a*n*n)/(1-expm(pi*a*(2*n+1))))*all1*all1
# real min singular .5 -> q>=|m|²/4, Mills prefactor <=4/pi<2; reciprocal min singular1 prefactor <=2/pi<1.
xi=I(-4)
for q,c in ar.items():xi+=c*erfc_over_r(q)
for q,c in bg.items():xi+=2*c*expm(pi*q)/(pi*q)
tailbound=tail(F(1,4),7,2).h+tail(F(1),6,1).h;xi+=I(0,tailbound)
print('BCC xi0=',str(xi.l),str(xi.h),float(xi.l),float(xi.h),'tail',float(tailbound),flush=True)
N=27;L=root(72*pi,3)
print('scale',float(L.l),float(L.h),flush=True)
# Lower shells 0->1,2->12,4->6; fill8 norm6 = T96.
T=F(96);lex=F(-51103,630);best=F(-3251,40)
def energy(t,v,rs):
 Ell=L*rs
 return (2*pi*pi*t/(Ell*Ell)+2*v/(pi*Ell))/N+xi/(2*Ell)
for rs in [10,30,50,70,90]:
 e=energy(T,lex,F(rs));f=energy(T,best,F(rs));print(rs,'lex',float(e.h),'best',float(f.h),'gain min',float(e.l-f.h),flush=True)
# Exact frozen integer extension and prior cluster/HF comparisons.
A=json.loads(Path('anchors.json').read_text());S=json.loads(Path('sources.json').read_text());R=json.loads(Path('extension_rows.json').read_text());F0={a['id']:a for a in A};out=[]
def fixed(e):return [str(lo(e.l,10**12)),str(hi(e.h,10**12))]
def re(r,rs):
 z=int(r['Z']);t=F(int(r['T']),z);v=sum(F(int(x),int(m)*z)for m,x in r['V'].items());return energy(t,v,rs)
for r in R:
 rs=F(r['rs']);e=re(r,rs);b=energy(T,best,rs)
 assert e.h<b.l
 print('extension',r['count'],r['rs'],float(e.h),'vs diag gain',float(b.l-e.h))
R64=[r for r in R if r['count']==64]
for s in S:
 a=F0[s['id']];assert s['sha']==a['sha'] and s['n']==27 and s['params']['N_up']==27 and s['params']['N_dn']==0 and s['params']['twist']=='Gamma'
 rs=F(a['rs']);assert rs==F(s['params']['rs'])
 old=F(a['upper']);e,w=min(((re(r,rs),r['rs'])for r in R64),key=lambda z:z[0].h)
 di=energy(T,best,rs);hf=energy(T,lex,rs);assert di.h<hf.l
 nom=min(F(z['energy'])for z in s['nominal'])/27
 assert nom<min(e.l,old)
 if rs==10:assert hf.h<=old and e.h<di.l<old
 else:assert old<e.l
 row=dict(id=s['id'],sha=s['sha'],rs=str(rs),witness_rs=w,HF=fixed(hf),optimized_diag=fixed(di),extension=fixed(e),prior=str(old),strict=e.h<old,nominal_best=str(nom),gain_lower=str(lo(old-e.h,10**12)))
 out.append(row)
 print(s['id'],'U',float(e.h),'prior',float(old),'gain',float(old-e.h), 'strict',e.h<old,flush=True)
print('ROWS',json.dumps(out,separators=(',',':')))
