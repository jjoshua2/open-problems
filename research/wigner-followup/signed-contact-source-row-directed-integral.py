from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
S=10**18;Z=F(391,1000)
QLO=F(324679254169772833783550212097129381956412425050047392902795,10**60)
QHI=F(324679254169772833783550212097129381956421809538816682723955,10**60)
# Exact certified source TaylorRows00 tr0_0_0_0 and TaylorRows10 tr1_0_0_0 at n=0,y=0,l=0.
ROWS=([["-310627079097082178072923986867761465837071218935033349773853","-310627079097082178063118274154035356158754197590155965641166"],["353829196146230030168047907444064791912456424396982714640031","353829196146230030175099839368987204335446960136762780186307"],["-483169025561007177509694290870217463910395993362159738691839","-483169025561007177361993851881727100628698146249150156641063"],["696790370593526751569004199663519520613599376826935327342040","696790370593526751623657129039898498341987982476803480155038"],["776720069120214335810638029134608472751440717954793103515595","776720069120214335967184999696320074536128050804987504525818"],["400251014916968479639782742773764022416132335844181590740213","400251014916968479706971544397951880890928862379172327314014"],["18843983881606130488631914581623292223121193130096760516819","18843983881606130606751317837848826285292126167312083414141"],["16573469530357650188739920338582793346555232044366137412890","16573469530357650255368719055320262986766741782515978285771"]],[["-376225907036466717497512999227363635142277521605628478070250","-376225907036466717487707286513582077147026032135913192168340"],["321944781721467240656724111722731508592203035973484717430566","321944781721467240663776043647698306044843837986636396825829"],["-48616828985707993868775808265770014295961991842083399197323","-48616828985707993721075369274777667599695294424594740596274"],["788162705153727894034682243291809208871421428516441901290308","788162705153727894089335172669177490547308770178274436147063"],["405094550931871463200294195904828087641189561151440673005791","405094550931871463356841166472128937729524781512142279693740"],["111354014587842592164691465872401835894066811988800580811723","111354014587842592231880267500501186993689506705309337902256"],["20790397299857525087523259796120619741139325646798039995274","20790397299857525205642663052184377691165436114394125222344"],["33967791675520508834299113028100662359868284115313909529859","33967791675520508900927911744650360187823782851427037287044"]])
def lo(x):return F(x.numerator*S//x.denominator,S)
def hi(x):return -lo(-x)
class I:
 def __init__(self,l,h=None):
  self.l=F(l);self.h=F(l if h is None else h);assert self.l<=self.h
 @staticmethod
 def of(x): return x if isinstance(x,I) else I(x)
 @staticmethod
 def out(l,h):return I(lo(l),hi(h))
 def __add__(self,b):
  b=I.of(b);return I.out(self.l+b.l,self.h+b.h)
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,b):return self+-I.of(b)
 def __rsub__(self,b):return I.of(b)+-self
 def __mul__(self,b):
  b=I.of(b);v=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h]
  return I.out(min(v),max(v))
 __rmul__=__mul__
 def inv(self):
  assert self.l>0
  return I.out(1/self.h,1/self.l)
 def __truediv__(self,b):return self*I.of(b).inv()
 def __rtruediv__(self,b):return I.of(b)*self.inv()
 def sqrt(self):
  assert self.l>=0
  a=isqrt((self.l*S*S).numerator//(self.l*S*S).denominator);b=isqrt((self.h*S*S).numerator//(self.h*S*S).denominator)
  return I(F(a,S),F(b,S)if F(b,S)**2==self.h else F(b+1,S))
 def positive(self):
  assert self.h>=0
  return I(max(F(0),self.l),self.h)
@lru_cache(None)
def exp_point(q):
 assert 0<=q<=256
 y=-q/256;term=F(1);v=term
 for n in range(1,19):
  term*=y/n;v+=term
  if n==17:l=v
 assert 0<=l<=v<=1
 l=lo(l);h=hi(v)
 for _ in range(8):l=lo(l*l);h=hi(h*h)
 return l,h
def ex(x):
 x=I.of(x);assert x.l>=0
 return I(exp_point(x.h)[0],exp_point(x.l)[1])
pi=I(F(157,50),F(22,7));sqrt3=I(F(1732,1000),F(1733,1000));assert sqrt3.l**2<3<sqrt3.h**2
tau=2*pi/sqrt3;kappa=pi*F(17,50);tau2=tau*tau
assert F(362,100)<tau.l<tau.h<F(363,100)
Q=I(QLO,QHI);boxes=[[I(F(int(l),10**60),F(int(h),10**60))for l,h in row]for row in ROWS]
def jet(u):
 z=u.inv();e=[z,I(1)]
 for n in (2,3,6):
  E=ex(n*u);e.extend([z*E,E])
 err=I(F(-6,1000),F(6,1000))
 return [(2*sum((a*b for a,b in zip(row,e)),I(0))+err)/Q for row in boxes]
def integrands(t):
 u=t-kappa;assert u.l>0
 C0,C1=jet(u)
 d=(u-C0).positive();s=C1.positive();w=u*ex(t);rt=t.sqrt()
 # Additional exact source ordinary left bound for admissible t, C0<1/Z.
 d=I(max(d.l,max(F(0),u.l-1/Z)),d.h)
 l=w*(d+s)/rt
 p=w*(rt*ex(t/100)*d+tau2*ex(tau2/(100*t))*s/(t*rt))
 return l,p
# fixed generic integration, first partial interval widened for upper only
L=I(0);P=I(0);a=F(363,100);T=F(32);step=F(1,32);cells=0
while a<T:
 b=min(T,a+step);f,g=integrands(I(a,b));L+=f*(b-a);P+=g*(b-a);a=b;cells+=1
f,g=integrands(I(F(362,100),F(363,100)))
# Actual tau within this interval; no positive lower contribution claimed.
L+=I(0,f.h/100);P+=I(0,g.h/100)
# explicit t>=T contact tail using |J_side''/Q|<=938.
e=exp_point(T)[1]
LT=e*(T*T+2*T+2+1876*(T+1))
PT=e*(T**3+3*T*T+6*T+6+938*(T*T+2*T+2)+15008)
L+=I(0,LT);P+=I(0,PT);assert L.l>0 and P.l>0
rad=6/pi.sqrt()*(P*P)/L
# denominator physical L''=4/(a^3 sqrt(pi))*I_L, a= sqrt(2/sqrt3)
aa=(2/sqrt3).sqrt()
Lphysical=4*L/(aa*aa*aa*pi.sqrt())
# outward display rational to 1e-6
def show(v):
 return (v.l.numerator*10**6//v.l.denominator,-((-v.h*10**6).numerator//(-v.h*10**6).denominator))
print('cells',cells,'I_L',show(L),'I_P',show(P),'Lphysical',show(Lphysical),'a3Gamma',show(rad))
print('tail ceilings 1e-12',-((-LT*10**12).numerator//(-LT*10**12).denominator),-((-PT*10**12).numerator//(-PT*10**12).denominator))
print('exact',[(str(x.l),str(x.h))for x in (L,P,Lphysical,rad)])
