import json
SOURCE=[{"id":"HEG3D/rect-3x3x2_36_P_18_18_5","rs":"5","sha":"02b6cba69d7b475ec02c05703e1455c5f94cdc26","nominal_best":"-272256/3600000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_10","rs":"10","sha":"949b834b26d31b0a19edad92c56fa493123f5d2b","nominal_best":"-1934627/36000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_30","rs":"30","sha":"7eeb5abb05eef6be9d2a35c31851fc9a98885247","nominal_best":"-409059799999/18000000000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_50","rs":"50","sha":"7bbf7eb082c989bbe3faf1395779d528ce9e0bbd","nominal_best":"-521926099999/36000000000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_80","rs":"80","sha":"92de696f5c1dbd5be40b1154e4521244e85fd666","nominal_best":"-3404231/360000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.6","rs":"86.6","sha":"3bfa896a829e784713b2730f08177b1e8b0a2f2d","nominal_best":"-1054831/120000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.7","rs":"86.7","sha":"3713f3cff837ec27a066ca3cfa249bc02689cee7","nominal_best":"-3161131/360000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.8","rs":"86.8","sha":"51c132fabfa56dd06dc28b971ae8495113ab92d6","nominal_best":"-1052591/120000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.9","rs":"86.9","sha":"bf7458b4e46668dfdcee726a2f412a3017edc1be","nominal_best":"-525737/60000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_87","rs":"87","sha":"c4d647373106673859a70caa0c12d4cdfb5e1863","nominal_best":"-525181/60000000"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_87.1","rs":"87.1","sha":"b9dd00bc7ae5fbcbc1cfdb954f6a3a86cb5dd76c","nominal_best":"-6148/703125"},{"id":"HEG3D/rect-3x3x2_36_P_18_18_100","rs":"100","sha":"f9dd6f7cbd2e6380fe3dcc71eb52cb4664f4692e","nominal_best":"-1384717/180000000"}]
OLD={"HEG3D/rect-3x3x2_36_P_18_18_10":{"id":"HEG3D/rect-3x3x2_36_P_18_18_10","sha":"949b834b26d31b0a19edad92c56fa493123f5d2b","rs":"10","HF":["-3668310841/100000000000","-36683108409/1000000000000"],"old_HF_upper":"-36683108361883/1000000000000000","best":["-36847718819/1000000000000","-18423859409/500000000000"],"incomplete":["-3668310841/100000000000","-36683108409/1000000000000"],"trivial":["-3633050471/100000000000","-36330504709/1000000000000"],"gain_lower":"164610409/1000000000000","nominal_best":"-1934627/36000000"},"HEG3D/rect-3x3x2_36_P_18_18_100":{"id":"HEG3D/rect-3x3x2_36_P_18_18_100","sha":"f9dd6f7cbd2e6380fe3dcc71eb52cb4664f4692e","rs":"100","HF":["-4711791717/1000000000000","-1177947929/250000000000"],"old_HF_upper":"-588973963907/125000000000000","best":["-4728252757/1000000000000","-1182063189/250000000000"],"incomplete":["-4711791717/1000000000000","-1177947929/250000000000"],"trivial":["-4676531347/1000000000000","-2338265673/500000000000"],"gain_lower":"205763/12500000000","nominal_best":"-1384717/180000000"},"HEG3D/rect-3x3x2_36_P_18_18_30":{"id":"HEG3D/rect-3x3x2_36_P_18_18_30","sha":"7eeb5abb05eef6be9d2a35c31851fc9a98885247","rs":"30","HF":["-1850524849/125000000000","-14804198791/1000000000000"],"old_HF_upper":"-14804198775117/1000000000000000","best":["-29021619/1953125000","-14859068927/1000000000000"],"incomplete":["-1850524849/125000000000","-14804198791/1000000000000"],"trivial":["-587466569/40000000000","-458958257/31250000000"],"gain_lower":"6858767/125000000000","nominal_best":"-409059799999/18000000000000"},"HEG3D/rect-3x3x2_36_P_18_18_50":{"id":"HEG3D/rect-3x3x2_36_P_18_18_50","sha":"7bbf7eb082c989bbe3faf1395779d528ce9e0bbd","rs":"50","HF":["-4595849397/500000000000","-9191698793/1000000000000"],"old_HF_upper":"-9191698783609/1000000000000000","best":["-2306155219/250000000000","-73796967/8000000000"],"incomplete":["-4595849397/500000000000","-9191698793/1000000000000"],"trivial":["-4560589027/500000000000","-9121178053/1000000000000"],"gain_lower":"32922081/1000000000000","nominal_best":"-521926099999/36000000000000"},"HEG3D/rect-3x3x2_36_P_18_18_80":{"id":"HEG3D/rect-3x3x2_36_P_18_18_80","sha":"92de696f5c1dbd5be40b1154e4521244e85fd666","rs":"80","HF":["-5853507671/1000000000000","-585350767/100000000000"],"old_HF_upper":"-2926753832121/500000000000000","best":["-1468520993/250000000000","-5874083971/1000000000000"],"incomplete":["-5853507671/1000000000000","-585350767/100000000000"],"trivial":["-363089513/62500000000","-5809432207/1000000000000"],"gain_lower":"20576301/1000000000000","nominal_best":"-3404231/360000000"},"HEG3D/rect-3x3x2_36_P_18_18_86.6":{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.6","sha":"3bfa896a829e784713b2730f08177b1e8b0a2f2d","rs":"433/5","HF":["-542015179/100000000000","-5420151789/1000000000000"],"old_HF_upper":"-67751897297/12500000000000","best":["-67989499/12500000000","-5439159919/1000000000000"],"incomplete":["-542015179/100000000000","-5420151789/1000000000000"],"trivial":["-5379435427/1000000000000","-2689717713/500000000000"],"gain_lower":"1900813/100000000000","nominal_best":"-1054831/120000000"},"HEG3D/rect-3x3x2_36_P_18_18_86.7":{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.7","sha":"3713f3cff837ec27a066ca3cfa249bc02689cee7","rs":"867/10","HF":["-2707039141/500000000000","-5414078281/1000000000000"],"old_HF_upper":"-338379892247/62500000000000","best":["-679133061/125000000000","-5433064487/1000000000000"],"incomplete":["-2707039141/500000000000","-5414078281/1000000000000"],"trivial":["-2686704441/500000000000","-5373408881/1000000000000"],"gain_lower":"9493103/500000000000","nominal_best":"-3161131/360000000"},"HEG3D/rect-3x3x2_36_P_18_18_86.8":{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.8","sha":"51c132fabfa56dd06dc28b971ae8495113ab92d6","rs":"434/5","HF":["-2704009179/500000000000","-5408018357/1000000000000"],"old_HF_upper":"-1081603670497/200000000000000","best":["-5426982691/1000000000000","-542698269/100000000000"],"incomplete":["-2704009179/500000000000","-5408018357/1000000000000"],"trivial":["-1341848953/250000000000","-5367395811/1000000000000"],"gain_lower":"4741083/250000000000","nominal_best":"-1052591/120000000"},"HEG3D/rect-3x3x2_36_P_18_18_86.9":{"id":"HEG3D/rect-3x3x2_36_P_18_18_86.9","sha":"bf7458b4e46668dfdcee726a2f412a3017edc1be","rs":"869/10","HF":["-2700985987/500000000000","-5401971973/1000000000000"],"old_HF_upper":"-1350492991969/250000000000000","best":["-1355228621/250000000000","-5420914483/1000000000000"],"incomplete":["-2700985987/500000000000","-5401971973/1000000000000"],"trivial":["-2680698087/500000000000","-5361396173/1000000000000"],"gain_lower":"18942509/1000000000000","nominal_best":"-525737/60000000"},"HEG3D/rect-3x3x2_36_P_18_18_87":{"id":"HEG3D/rect-3x3x2_36_P_18_18_87","sha":"c4d647373106673859a70caa0c12d4cdfb5e1863","rs":"87","HF":["-5395939083/1000000000000","-2697969541/500000000000"],"old_HF_upper":"-1079187815369/200000000000000","best":["-270742991/50000000000","-5414859819/1000000000000"],"incomplete":["-5395939083/1000000000000","-2697969541/500000000000"],"trivial":["-2677704961/500000000000","-5355409921/1000000000000"],"gain_lower":"591273/31250000000","nominal_best":"-525181/60000000"},"HEG3D/rect-3x3x2_36_P_18_18_87.1":{"id":"HEG3D/rect-3x3x2_36_P_18_18_87.1","sha":"b9dd00bc7ae5fbcbc1cfdb954f6a3a86cb5dd76c","rs":"871/10","HF":["-134747991/25000000000","-5389919639/1000000000000"],"old_HF_upper":"-5389919634313/1000000000000000","best":["-2704409327/500000000000","-5408818653/1000000000000"],"incomplete":["-134747991/25000000000","-5389919639/1000000000000"],"trivial":["-5349437011/1000000000000","-534943701/100000000000"],"gain_lower":"18899013/1000000000000","nominal_best":"-6148/703125"}}
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import isqrt
import sys
# Outward scaled integer interval arithmetic; all operations rounded at 10^-38.
D=10**42
class I:
 def __init__(self,a,b=None,raw=False):
    if raw:self.a,self.b=a,b
    else:
      a=F(a); b=a if b is None else F(b)
      self.a=a.numerator*D//a.denominator;self.b=-((-b.numerator*D)//b.denominator)
    assert self.a<=self.b
 def __add__(s,o):
    o=cast(o);return I(s.a+o.a,s.b+o.b,True)
 __radd__=__add__
 def __neg__(s):return I(-s.b,-s.a,True)
 def __sub__(s,o):return s+-cast(o)
 def __rsub__(s,o):return cast(o)+-s
 def __mul__(s,o):
    o=cast(o);v=[a*b for a in [s.a,s.b] for b in [o.a,o.b]]
    return I(min(v)//D,-((-max(v))//D),True)
 __rmul__=__mul__
 def __truediv__(s,o):
    o=cast(o);assert o.a*o.b>0
    v=[F(a*D,b) for a in [s.a,s.b]for b in [o.a,o.b]]
    lo=min(v);hi=max(v)
    return I(lo.__floor__(),hi.__ceil__(),True)
 def __rtruediv__(s,o):return cast(o)/s
 def __repr__(s):return str((s.a/D,s.b/D))
def cast(o):return o if isinstance(o,I) else I(o)
def atan(m,n):
  a=sum((F((-1)**j,m**(2*j+1)*(2*j+1))for j in range(n)),F())
  b=a+F((-1)**n,m**(2*n+1)*(2*n+1))
  return I(min(a,b),max(a,b))
pi=16*atan(5,48)-4*atan(239,24)
def sqrt(s):
 s=cast(s);return I(isqrt(s.a*D),isqrt(s.b*D)+1,True)
def cbrt(s):
 s=cast(s)
 def b(a):
  a*=D*D;lo=0;hi=1
  while hi**3<=a:hi*=2
  while hi-lo>1:
   mid=(hi+lo)//2
   if mid**3<=a:lo=mid
   else:hi=mid
  return lo
 return I(b(s.a),b(s.b)+1,True)
def exp_neg(x):
 x=cast(x)
 def one(v):
  if v>80*D:return I(0,exp_neg(I(80)).b,True)
  u=I(1);s=u;t=I(v,v,True)
  for j in range(1,161):u=u*t/j;s=s+u
  tail=u*t/161/(1-t/162)
  return 1/I(s.a,(s+tail).b,True)
 a,b=one(x.b),one(x.a)
 return I(a.a,b.b,True)
def erfc(r2):
 # sqrt(pi)*r splitting. Integral with alternating Taylor enclosure at moderate x=pi*r2.
 x=pi*r2
 if x.a>35*D:return I(0,(exp_neg(x)/(pi*sqrt(r2))).b,True)
 u=I(1);s=u
 for j in range(1,201):
  u=-u*x/j;s=s+u/(2*j+1)
 tail=-u*x/201/403
 return 1-2*sqrt(r2)*I((s+tail).a,s.b,True)
# Independent L=6a units, A=diag(1/2,1/2,1/3), B=diag(2,2,3), Omega=1/12.
# α=sqrt(pi) in L units (different from author's α=sqrt(pi) in a units).
ar=Counter();br=Counter()
for x,y,z in product(range(-18,19),repeat=3):
 if x or y or z:ar[F(x*x+y*y,4)+F(z*z,9)]+=1
for x,y,z in product(range(-4,5),repeat=3):
 if x or y or z:br[4*(x*x+y*y)+9*z*z]+=1
xi=I(-14)
for q,n in ar.items():xi+=n*erfc(q)/sqrt(q)
for q,n in br.items():xi+=12*n*exp_neg(pi*q)/(pi*q)
# Real tail min length² >= |m|²/9, reciprocal >=4|m|²;
# omitted n>=19 or>=5 respectively: each prefactor ≤1 by Mills/self pref.
def gauss_tail(a,n):
 S=1+2*exp_neg(a)/(1-exp_neg(3*a))
 return 3*2*exp_neg(n*n*a)/(1-exp_neg((2*n+1)*a))*S*S
tail=gauss_tail(pi/9,19)+gauss_tail(4*pi,5)
xi+=I(0,tail.b,True)
print("xi_L",xi.a,xi.b,"scale",D,"xi_a",xi/6,"tail",tail)
L0=cbrt(576*pi)
def E(r,V):
 L=L0*r
 return (2*pi*pi*314/(L*L)+12*V/(pi*L))/36+xi/(2*L)
D0=F(-843416993,31724550);best=F(-755035241,28199600)
rows=[]
for rj in SOURCE:
 r=F(rj["rs"]);h=E(r,D0);e=E(r,best);t=E(r,D0+F(8339,20592))
 assert e.b<h.a and t.a>h.b
 p=int(1e12)
 def outward(x):return [F((x.a*p)//D,p),F(-((-x.b*p)//D),p)]
 hf=outward(h);bv=outward(e);tv=outward(t);gain=F(((h.a-e.b)*p)//D,p)
 assert F(rj["nominal_best"])<bv[0]
 if rj["id"] in OLD:
  a=OLD[rj["id"]];assert h.b<=I(F(a["old_HF_upper"])).a
  assert hf==list(map(F,a["HF"])) and bv==list(map(F,a["best"])) and tv==list(map(F,a["trivial"]))
  assert gain>=F(a["gain_lower"])
 rows.append({"id":rj["id"],"rs":str(r),"HF":list(map(str,hf)),"best":list(map(str,bv)),"trivial":list(map(str,tv)),"gain":str(gain),"official_sha":rj["sha"],"nominal_best":rj["nominal_best"],"old_HF_anchor":rj["id"] in OLD})
 print(rj["id"],"upper",str(bv[1]),float(bv[1]),"gain",float(gain))
print("ROWS",json.dumps(rows,separators=(',',':')))
