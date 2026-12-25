
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
p=Path("qmbl_checkerboard_s1_stateclass")
# Independent geometry by all unordered vertex pairs, not crossed-square construction.
for L,W in [(6,8),(12,12),(12,24),(16,18)]:
 V=list(product(range(L),range(W)));N=len(V);H=set();Sd=set();Dg=set()
 for a,b in combinations(V,2):
  x,y=a;u,v=b;dx=min((u-x)%L,(x-u)%L);dy=min((v-y)%W,(y-v)%W)
  if dx+dy==1:Sd.add((a,b))
  elif dx==dy==1:
   # slope + pairs are odd parity; slope − pairs even parity.
   slope=1 if ((u-x)%L==(v-y)%W==1 or ((x-u)%L==(y-v)%W==1)) else -1
   if ((x+y)%2==1)==(slope==1):Dg.add((a,b))
 H=Sd|Dg;assert len(Sd)==2*N and len(Dg)==N and len(H)==3*N
 R=Counter(v for e in H for v in e);assert len(R)==N and set(R.values())=={6}
 for off in [0,1]:
  def tile(a):return ((a[0]-off)%L//2,(a[1]-off)%W//2)
  block=Counter(tile(a)for a in V);assert set(block.values())=={4}
  internal={e for e in H if tile(e[0])==tile(e[1])};assert len(internal)==N and internal<=Sd
  count=Counter();cross=set()
  # independently assemble all crossed K4 using known odd-anchor parity.
  for x,y in V:
   if (x+y)%2==0:continue
   q=[((x+i)%L,(y+j)%W)for i,j in [(0,0),(1,0),(1,1),(0,1)]]
   B={tuple(sorted((u,v)))for u,v in combinations(q,2)};assert B<=H and not cross.intersection(B)
   cross|=B
   inde=B&internal;assert len(inde)==2 and len(B-internal)==4
   for e in inde:count[e]+=1
   # exact groups one side pair each and all four cross pairs
   groups={}
   for a in q:groups.setdefault(tile(a),[]).append(a)
   g=list(groups.values());assert sorted(map(len,g))==[2,2]
   assert B-internal=={tuple(sorted((u,v)))for u,v in product(*g)}
  assert cross==H and set(count)==internal and set(count.values())=={1}
 # Diagonal chains: directed slope walk partitions vertices, no crossing site shared.
 remain=set(V);cycles=[]
 while remain:
  a=min(remain);cycle=[];v=a;slope=1 if sum(a)%2 else -1
  while v not in cycle:
   assert v in remain;remain.remove(v);cycle.append(v)
   q=((v[0]+1)%L,(v[1]+slope)%W)
   assert tuple(sorted((v,q))) in Dg
   v=q
  assert v==a;cycles.append(cycle)
 assert sum(map(len,cycles))==N
 if min(map(len,cycles))>=12:
  edges=Counter()
  for ring in cycles:
   for i in range(len(ring)):
    for j in range(11):edges[tuple(sorted((ring[(i+j)%len(ring)],ring[(i+j+1)%len(ring)])))]+=1
  assert set(edges)==Dg and set(edges.values())=={11}
 print("ALT GEOM",L,W,N,len(H),len(Sd),len(Dg),"two equivalent uncrossed tilings and chains",sorted(Counter(map(len,cycles)).items()))
# Independent exact polynomial identity via all monomial coefficients.
import numpy as np
Q=np.zeros((4,4),dtype=int)
for i in range(4):
 v=np.zeros(4,dtype=int);v[i]=v[(i+1)%4]=1;Q+=np.outer(v,v)
R=sum(np.outer(v,v)for v in [np.array([1,1,1,1]),np.array([1,0,-1,0]),np.array([0,1,0,-1])]);assert np.array_equal(Q,R)
# Arithmetic implications with actual exact upper and credited global lower.
U=F(-1511925817,10**9);Lsep=F(-3001,2000);Lglobal=F(-333,200);Lchain=F(-1424910027,10**9)
assert Lglobal<U<Lsep
print("SEP gap",Lsep-U,"minimum nonseparable decomposition weight",(Lsep-U)/(Lsep-Lglobal))
print("SIDE exchange total per site",U-Lchain,"mean per side bond",(U-Lchain)/2)
