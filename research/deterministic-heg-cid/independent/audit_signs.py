"""Independent exhaustive two-body operator check of sorted-pair Slater-Condon matrix."""
from itertools import product,combinations
from fractions import Fraction as Q
from collections import defaultdict
import numpy as np
k=[p for p in product((-1,0,1),repeat=3) if sum(x*x for x in p)<=1]
orb=[(s,p) for s in range(2) for p in k];K=len(k);ix={o:i for i,o in enumerate(orb)}
dets=[]
for up in combinations(range(K),2):
 for dn in combinations(range(K,2*K),2):
  o=up+dn
  if tuple(sum(orb[i][1][a] for i in o) for a in range(3))==(0,0,0):dets.append(sum(1<<i for i in o))
idx={d:i for i,d in enumerate(dets)}
def apply(d,i,creation):
 if bool(d&(1<<i))==creation:return None
 return d^(1<<i),(-1)**((d&((1<<i)-1)).bit_count())
def diff(i,j):return sum((x-y)**2 for x,y in zip(orb[i][1],orb[j][1]))
def same(i,j):return orb[i][0]==orb[j][0]
def formula(det):
 o=[i for i in range(2*K) if det>>i&1];col=idx[det];out=defaultdict(Q)
 out[col]=-sum(Q(1,diff(i,j)) for i,j in combinations(o,2) if same(i,j))
 for i,j in combinations(o,2):
  for a,b in combinations(range(2*K),2):
   if orb[i][0]+orb[j][0] != orb[a][0]+orb[b][0]:continue
   if tuple(x+y for x,y in zip(orb[i][1],orb[j][1])) != tuple(x+y for x,y in zip(orb[a][1],orb[b][1])):continue
   d,s1=apply(det,i,False);d,s2=apply(d,j,False)
   r=apply(d,b,True)
   if r is None:continue
   d,s3=r;r=apply(d,a,True)
   if r is None:continue
   d,s4=r;row=idx.get(d,-1)
   if row<0 or row==col:continue
   val=(Q(1,diff(a,i)) if same(a,i) and same(b,j) and diff(a,i) else Q())-(Q(1,diff(a,j)) if same(a,j) and same(b,i) and diff(a,j) else Q())
   out[row]+=val*s1*s2*s3*s4
 return dict(out)
def direct(det):
 out=defaultdict(Q)
 for i in range(2*K):
  for j in range(2*K):
   if i==j: continue
   r=apply(det,i,False)
   if r is None:continue
   d,s1=r;r=apply(d,j,False)
   if r is None:continue
   d,s2=r
   for a in range(2*K):
    if not same(a,i) or not diff(a,i):continue
    q=tuple(x-y for x,y in zip(orb[a][1],orb[i][1]))
    p=tuple(x-y for x,y in zip(orb[j][1],q))
    b=ix.get((orb[j][0],p))
    if b is None:continue
    r=apply(d,b,True)
    if r is None:continue
    dd,s3=r;r=apply(dd,a,True)
    if r is None:continue
    dd,s4=r;row=idx.get(dd,-1)
    if row>=0:out[row]+=Q(s1*s2*s3*s4,2*diff(a,i))
 return dict(out)
for det in dets:
 a=formula(det);b=direct(det)
 assert all(a.get(i,Q())==b.get(i,Q()) for i in range(len(dets))),(det,a,b)
print(len(dets),'determinants, all',len(dets)**2,'matrix elements agree exactly')
