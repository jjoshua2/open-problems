STREAMS=[["old","8001 999999999999522546641605 291353832662583534436995242\n3 -138312687931834306404354307\n4 -99768854590938973054862828\n8 -133029263918089119234527671\n11 -149019635185108157527043402\n12 -55903528441996767659503585\n16 -29857139926322638198516216\n19 -45654111130803647523532027\n20 -46063124990769953983269967\n24 -47176716534777713415314085\n27 4498711596858761399552288\n32 -11998988095065373791357894\n35 2651920980579599169128890\n36 1342661452927888080867617\n40 278666932394431840957475\n43 282384433916376360137193\n44 236416408146092844548146\n48 -20505621330475785159105\n51 131028709539699505771512\n52 125991379168349650398167\n56 -44241878176139814054495\n59 -24760222101223177360057\n64 -626095490185724689576\n67 -2082857087959920420114\n68 -2632730078686912733398\n72 -1903426211107196294464\n75 -2109950305301835925806\n76 -673182261802357257675\n80 -413325127246455087538\n"],["truncated","8001 998645011073061338953299 290944627937976794669222586\n3 -138161698762300658084673026\n4 -99658486746610078628382512\n8 -132870791242928437088985910\n11 -148361923457681267579695118\n12 -55830197172915784527867290\n16 -29816704599091201065274900\n19 -45584769497809864802030080\n20 -45998850717834625310202296\n24 -47118229213221128473552890\n27 4505215799037645539639934\n32 -11983022109911261094464070\n35 2658974144408455813888112\n36 1342434928497017800922524\n40 278637484382500562142224\n43 284616354840230366836580\n44 236416458503382836974992\n48 -20505580299073637690328\n51 132144649638032969743834\n52 125991383619296957252880\n56 -44241796171949169772800\n59 -24760222038099224764608\n64 -626095489839670030872\n67 -2082857087505934354176\n68 -2632730074205501380224\n72 -1903426208725364750328\n75 -2109950304965556612672\n76 -673182259522217803104\n80 -413325127264189525656\n"],["full","8165 999122007923839719401136 291088680986911865564469360\n3 -138214728225258201968154544\n4 -99697997229825573950253840\n8 -132929754685314309168788064\n11 -148895021763029329862553648\n12 -55856094224341000557759096\n16 -29833081754942358746895960\n19 -45608130611301354130294416\n20 -46020973358859507552744912\n24 -47137397322462360408818784\n27 4504979688992740233582272\n32 -11988531884607780967895808\n35 2656940876777844142684128\n36 1343407843611950277619944\n40 278906135511018548800800\n43 283893412995558471908880\n44 236416458503382836974992\n48 -20505580299073637690328\n51 131783178715697022279984\n52 125991383619296957252880\n56 -44241796171949169772800\n59 -24760222038099224764608\n64 -626095489839670030872\n67 -2082857087505934354176\n68 -2632730074205501380224\n72 -1903426208725364750328\n75 -2109950304965556612672\n76 -673182259522217803104\n80 -413325127264189525656\n"]]
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import isqrt
import sys
# Outward scaled integer interval arithmetic; all operations rounded at 10^-38.
D=10**38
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
  if v>40*D:return I(0,exp_neg(I(40)).b,True)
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
ar=Counter();br=Counter()
for a,b,c in product(range(-7,8),repeat=3):
 if a or b or c:
  ar[F((a+b)**2+(b+c)**2+(c+a)**2,4)]+=1
  br[(-a+b+c)**2+(a-b+c)**2+(a+b-c)**2]+=1
# alpha=sqrt(pi), background -4 and self -2.
xi=I(-6)
for r,n in ar.items():xi+=n*erfc(r)/sqrt(r)
for q,n in br.items():xi+=4*n*exp_neg(pi*q)/(pi*q)
# omitted |m|∞>=8, r²>=|m|²/4 and q²>=|m|²; bound both by exp(-pi |m|²/4)/(8pi)
a=pi/4
S=1+2*exp_neg(a)/(1-exp_neg(3*a))
tail=3*2*exp_neg(64*a)/(1-exp_neg(17*a))*S*S/(8*pi)
xi+=I(0,tail.b,True)
print("xi alternate alpha sqrt(pi)",xi,"tail",tail)
L=2*cbrt(16*pi*54/3)
for label,s in STREAMS:
 lines=s.strip().splitlines();n,Z,T=map(int,lines[0].split());V=sum((F(int(v),Z*int(m))for m,v in (row.split()for row in lines[1:])),F())
 E=(2*pi*pi*F(T,Z)/(L*L)+4*V/(pi*L))/54+xi/(2*L)
 print(label,E, "round 1e-10",E.a//10**28,-((-E.b)//10**28))
