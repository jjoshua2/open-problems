from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import isqrt
import json,sys
R=json.loads(sys.argv[1])
zero=(F(0),)*4;one=(F(1),F(0),F(0),F(0))
def sc(a,x):return tuple(x*t for t in a)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return add(a,sc(b,-1))
def power(k):
 k%=8
 return tuple(F((1 if k<4 else -1) if i==k%4 else 0) for i in range(4))
def mul(a,b):
 r=zero
 for i,x in enumerate(a):
  for j,y in enumerate(b):
   if x and y:r=add(r,sc(power(i+j),x*y))
 return r
def conj(a):
 r=zero
 for i,x in enumerate(a):r=add(r,sc(power(-i),x))
 return r
def q2(a,b):return (F(a),F(b),F(0),-F(b))
L=8;N=64;X=list(product(range(L),repeat=2))
E=set()
for p in X:
 for d in [(1,0),(0,1)]:
  q=((p[0]+d[0])%L,(p[1]+d[1])%L);E.add(tuple(sorted((p,q))))
assert len(E)==128
for row in R:
 V=F(row['V']);orbs=[];seen=set()
 for o in row['orbital']:
  i,j=o['k'];u,v=o['kQ'];assert (u,v)==((i+4)%8,(j+4)%8);assert (i,j) not in seen and (u,v) not in seen; seen.update([(i,j),(u,v)])
  # momentum energy ≤0 by cyclotomic exact real sign via sqrt2 directed interval
  energy=sc(add(add(power(i),power(-i)),add(power(j),power(-j))),-1)
  assert energy[2]==0 and energy[1]==-energy[3]
  if o['r'] is None:
   assert energy==zero;a2=b2=ab=F(1,2)
  else:
   r=F(o['r']);a=(1-r*r)/(1+r*r);b=2*r/(1+r*r);a2=a*a;b2=b*b;ab=a*b
   assert a2+b2==1
   lo=F(isqrt(2*10**36),10**18);hi=lo+F(1,10**18)
   assert max(energy[0]+energy[1]*lo,energy[0]+energy[1]*hi)<0
  assert a2-b2==F(o['c']) and 2*ab==F(o['s'])
  orbs.append((i,j,a2,b2,ab))
 assert len(seen)==64 and len(orbs)==32
 cache={}
 def P(p,q):
  dx=(q[0]-p[0])%8;dy=(q[1]-p[1])%8;eta=(-1)**sum(p);theta=(-1)**sum(q)
  key=(dx,dy,eta,theta)
  if key not in cache:
   val=zero
   for i,j,a2,b2,ab in orbs:
    # direct orbitals in 8th-root ring: multiply conjugate amplitude and amplitude
    weight=a2+b2*eta*theta+ab*(eta+theta)
    val=add(val,sc(power(i*dx+j*dy),weight))
   cache[key]=sc(val,F(1,N))
  return cache[key]
 dens={x:P(x,x) for x in X}
 assert all(t[1:]==zero[1:] for t in dens.values())
 assert sum(t[0] for t in dens.values())==32
 K=zero;I=zero
 for p,q in E:
  g=P(p,q);h=P(q,p);assert h==conj(g)
  K=sub(K,add(g,h))
  I=add(I,sub(mul(dens[p],dens[q]),mul(g,h)))
 K=sc(K,F(1,N));I=sc(I,F(1,N));T=add(K,sc(I,V))
 assert K==q2(*row['K']) and I==q2(*row['I']) and T==q2(*row['E'])
 lo=F(1414213562373095048,10**18);hi=F(1414213562373095049,10**18)
 assert lo*lo<2<hi*hi
 lower,upper=sorted((T[0]+T[1]*lo,T[0]+T[1]*hi))
 assert F(row['U'])>=upper
 print("independent cyclotomic all128 actual bonds",V,float(lower),float(upper),"exact E,K,I match, U",row['U'])
print("PASS all5 normalized disjoint Fourier trial anchors")
L2=F(-1603097,4800000);L1=F(-2541499086547,4800000000000);U4=F(-1597047107,10**10)
for V,U,L0,delta in [(F(4),U4,L2,F(2)),(F(61,20),F(-2038507277,10**10),L2,F(21,20)),(F(3),F(-2068200217,10**10),L2,F(1))]:
 for T in ([F(0),F(1,10),F(11,100)] if V==4 else [F(0)]):
  Icap=(U+F(329,500)*T-L0)/delta;D=128*Icap;M2=1-D/16
  print("exact cap",V,T,"D",D,"M2",M2,"physical",M2/4,"nn",1-D/64)
