from fractions import Fraction as F
from math import floor,ceil,isqrt
from itertools import product,combinations
from collections import Counter
from pathlib import Path
S=10**48
class I:
 def __init__(self,a,b=None,raw=False):
  if raw:self.l,self.h=int(a),int(b)
  else:self.l,self.h=floor(F(a)*S),ceil(F(a if b is None else b)*S)
  assert self.l<=self.h
 def __add__(self,b):b=iv(b);return I(self.l+b.l,self.h+b.h,True)
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l,True)
 def __sub__(self,b):return self+-iv(b)
 def __rsub__(self,b):return iv(b)+-self
 def __mul__(self,b):
  b=iv(b);v=[a*c for a in (self.l,self.h)for c in (b.l,b.h)];return I(min(v)//S,-(-max(v)//S),True)
 __rmul__=__mul__
 def __truediv__(self,b):
  b=iv(b);assert b.l>0;v=[F(a*S,c)for a in (self.l,self.h)for c in (b.l,b.h)];return I(floor(min(v)),ceil(max(v)),True)
 def __rtruediv__(self,b):return iv(b)/self
 def sqrt(self):assert self.l>=0;return I(isqrt(self.l*S),isqrt(self.h*S)+1,True)
 def cbrt(self):
  def root(x):
   l=0;h=1<<(max(1,x.bit_length()//3+2))
   while h-l>1:
    m=(l+h)//2
    if m**3<=x:l=m
    else:h=m
   return l
  return I(root(self.l*S*S),root(self.h*S*S)+1,True)
 def f(self):return F(self.l,S),F(self.h,S)
def iv(x):return x if isinstance(x,I)else I(x)
def atan(q,n):
 a=sum(F((-1)**i,(2*i+1)*q**(2*i+1))for i in range(n));b=a+F((-1)**n,(2*n+1)*q**(2*n+1));return I(min(a,b),max(a,b))
PI=16*atan(5,55)-4*atan(239,22)
def expneg(x):
 # Taylor at x/256 (small argument) then 8 positive squarings; alternating remainder.
 t=I(1);z=t;u=x/I(256);assert 0<=u.l and u.h<=S
 for j in range(1,43):t=-t*u/I(j);z+=t
 t=-t*u/I(43);z=I(z.l+t.l,z.h,True);assert z.l>0
 for _ in range(8):z=z*z
 return z
def erfc(d):
 if d>=17:return I(0, (expneg(PI*d)/(PI*I(d).sqrt())).f()[1])
 # erf(sqrt(pi*d))=2sqrt(d) sum_j (-pi*d)^j/[j!(2j+1)]. Integral Taylor remainder sign.
 x=PI*d;t=I(1);z=I(1)
 for j in range(1,193):t=-t*x/I(j);z+=t/I(2*j+1)
 rem=-t*x/I(193*387);z=I(z.l+rem.l,z.h,True)
 v=1-2*I(d).sqrt()*z
 return I(max(0,v.l),min(S,v.h),True)
# Independent full cube radius4; for omitted coords >=5 use e^-π(25+11(n−5)); separate union bound.
count=Counter(sum(x*x for x in q)for q in product(range(-4,5),repeat=3)if any(q));xi=I(-3)
for d,c in count.items():
 xi+=c*(erfc(d)/I(d).sqrt()+expneg(PI*d)/(PI*d))
g=1+2*expneg(PI)/(1-expneg(PI*3));tail=6*expneg(PI*25)/(1-expneg(PI*11))*g*g*2/PI
xi+=I(0,tail.f()[1]);assert F('-2.837297479481')<xi.f()[0]<=xi.f()[1]<F('-2.837297479480')
print('PASS independent Ewald cube4 / Taylor and directed tail',float(xi.f()[0]),float(xi.f()[1]),'width',float(xi.f()[1]-xi.f()[0]),flush=True)

import json
LOGS=json.loads("{\"full\":\"12157 9998052660460250368516 1570740237836010919556784\\n1 -1400653276885768759807632\\n2 -2260903245525170855545416\\n3 -1230331235092058377733152\\n4 -659331719131304147111760\\n5 -1921908490074832666522368\\n6 -1423001409776556785085888\\n8 -597218187983178733219560\\n9 -556284814407690001007904\\n10 -458793213120638084307504\\n11 -466905149608683886894080\\n12 -76367116198739969695448\\n13 32770545574384410348816\\n14 49767740685957439648896\\n16 -60035819147814303343080\\n17 20213409849431849061744\\n18 10265033373175524390312\\n19 1019657020442175273360\\n20 1137690206984770315608\\n21 2613350014991864623584\\n22 603814046174700845520\\n24 -190709638421296304208\\n25 280840843610016292128\\n26 600409108223690534832\\n27 -138987064906422535104\\n29 -74394369698253542304\\n30 -45386758113457030944\\n32 -2626777533059089680\\n33 -6522463861123662432\\n34 -4390505434616938080\\n35 -4355126568470066784\\n36 -3404951932258693656\\n37 -4607556583890168192\\n38 -2186141158879405248\\n40 -1093070579439702624\\n\",\"trunc\":\"12001 9997050540190713333160 1570569877390189623546264\\n1 -1400532825918946552539102\\n2 -2260722191360243879844456\\n3 -1228226077474684655102708\\n4 -659262769208857658165902\\n5 -1921713409266693525497136\\n6 -1422852730834275434580636\\n8 -597159115661445387296380\\n9 -556220767398601677271200\\n10 -458736891324175076313780\\n11 -466852624163546591613522\\n12 -76357441555991334657008\\n13 32773860935569087860000\\n14 49772001328511145780108\\n16 -60029806426197081130944\\n17 20218567040211032830944\\n18 10266691053767863145904\\n19 1023073356109662173082\\n20 1139496455458989717996\\n21 2615972256283071504528\\n22 605424133367968342854\\n24 -188929245288548470350\\n25 280840843610016292128\\n26 600409108223690534832\\n27 -137899791667145331486\\n29 -74394369698253542304\\n30 -45386758113457030944\\n32 -2626777533059089680\\n33 -6522463861123662432\\n34 -4390505434616938080\\n35 -4355126568470066784\\n36 -3404951932258693656\\n37 -4607556583890168192\\n38 -2186141158879405248\\n40 -1093070579439702624\\n\"}")
LOGS['old']=Path('qmbl_sc_cid66_114/n66_c14_12k/contraction1.txt').read_text()
for key,txt in LOGS.items():
 lines=txt.splitlines();dim,Z,T=map(int,lines[0].split());v=sum(F(int(w),Z*int(d))for d,w in [line.split()for line in lines[1:]])
 L=(4*PI*66/3).cbrt();E=(2*PI*PI*F(T,Z)/(L*L)+v/(PI*L))/66+xi/(2*L)
 a,b=E.f(); print(key, float(a),float(b), 'outward12',str(F(floor(a*10**12),10**12)),str(F(ceil(b*10**12),10**12)),flush=True)
