from fractions import Fraction as F
from math import comb
import json
def output(*v): print(*v)
def tile(L,V,r):
 n=L*L
 ed=[(x*L+y,(x+1)*L+y) for x in range(L-1) for y in range(L)]+[(x*L+y,x*L+y+1) for x in range(L) for y in range(L-1)]
 occ=sum(1<<(x*L+y) for x in range(L) for y in range(L) if (x+y)%2==0)
 M=len(ed)
 a=(1-M*r*r)/(1+M*r*r); b=2*r/(1+M*r*r)
 def hop(s,i,j):
  if (s>>i&1) and not(s>>j&1):
   t=s^(1<<i)
   return t^(1<<j),(-1)**((s&((1<<i)-1)).bit_count()+(t&((1<<j)-1)).bit_count())
 v={occ:a}
 for i,j in ed:
  h=hop(occ,i,j) or hop(occ,j,i)
  assert h and h[0] not in v
  v[h[0]]=b*h[1]
 assert sum(c*c for c in v.values())==1
 assert all(s.bit_count()==n//2 for s in v)
 K=F(0); I=F(0)
 for s,c in v.items():
  I+=c*c*sum((s>>i&1)*(s>>j&1) for i,j in ed)
  for i,j in ed:
   for p,q in [(i,j),(j,i)]:
    h=hop(s,p,q)
    if h: K-=c*h[1]*v.get(h[0],0)
 den=[sum(c*c*(s>>i&1) for s,c in v.items()) for i in range(n)]
 assert sum(den)==n//2
 seam=sum(den[(L-1)*L+y]*den[y] for y in range(L))+sum(den[x*L+L-1]*den[x*L] for x in range(L))
 assert K==-2*M*a*b
 E=(K+V*(I+seam))/n
 # separate analytic expressions and direct local CAR proof match
 deg=[sum(i in e for e in ed) for i in range(n)]
 assert I==sum(deg[i]*(deg[i]-1) for i in range(n) if not(occ>>i&1))*b*b
 assert all(den[i]==(1-deg[i]*b*b if occ>>i&1 else deg[i]*b*b) for i in range(n))
 return E,K,I,seam
for L,j in [(2,410),(4,355),(6,300),(8,255)]:
 E,K,I,S=tile(L,F(4),F(j,10000))
 output('tile',L,j,str(E),float(E),'negativity',str(-E/4),float(-E/4))
 if L==4:
  assert E < -F(1094,10000)
  # all T square canonical, use ln2<.694
  for T in [F(0),F(1,10),F(15,100)]:
   B=(-E-T*F(694,1000))/4
   assert B>0
   output('uniform',str(T),str(B),float(B))
# exact exp lower bounds entropy per site
def exp_partial(x,k):
 z=term=F(1)
 for j in range(1,k+1): term*=x/j;z+=term
 return z
assert exp_partial(F(694,1000),8)>2
assert exp_partial(64*F(658,1000),150)>comb(64,32)
U={1:-F(285097013,625000000),2:-F(2891613809,10000000000),4:-F(1597047107,10000000000)}
# finite free energy exact: sum negative shell in Q(sqrt2); sqrt2 upper chosen
C=[(1,F(0)),(0,F(1,2)),(0,F(0)),(0,-F(1,2)),(-1,F(0)),(0,-F(1,2)),(0,F(0)),(0,F(1,2))]
from math import isqrt
q=10**20;lo=F(isqrt(2*q*q),q);hi=lo+F(1,q)
ks=[]
for i in range(8):
 for j in range(8):
  x,y=-2*(C[i][0]+C[j][0]),-2*(C[i][1]+C[j][1])
  el=x+y*(lo if y>=0 else hi);eh=x+y*(hi if y>=0 else lo)
  assert eh<=0 or el>=0
  if eh<0:ks.append(el)
assert len(ks)==25
K0=sum(ks)/64
assert K0 > -F(791053391,10**9)
for v,u in U.items():
 for T in [F(0),F(1,10),F(11,100),F(1,5),F(3,20),F(9,100),F(2,5),F(6,25)]:
  E=u+T*F(658,1000)
  B=-E/4 if v>=2 else (-2*E+K0)/4
  output('finite',v,str(T),str(B),float(B),'positive',B>0)
# half torus stripe exact, no asymptotic order inference
for L in (4,8,16,32):
 z=[1 if x<L//2 else -1 for x in range(L) for y in range(L)]
 edges=[(x*L+y,((x+1)%L)*L+y) for x in range(L) for y in range(L)]+[(x*L+y,x*L+(y+1)%L) for x in range(L) for y in range(L)]
 assert sum(z)==0 and sum(z[x*L+y]*(-1)**(x+y) for x in range(L) for y in range(L))==0
 assert sum(z[i]!=z[j] for i,j in edges)==2*L
 output('stripe control',L,'D/N',str(F(2,L)))
