from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import prod
import json,time,resource
STEP=((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1))
def neighbors(p):
 x,y=p
 return {(x+a,y+b)for a,b in STEP if (x+a)%2 or (y+b)%2}
def canon(S):
 out=[]
 for f in (False,True):
  T=[(y,x)if f else (x,y)for x,y in S]
  for _ in range(6):
   a=min(x for x,y in T)//2*2;b=min(y for x,y in T)//2*2
   out.append(tuple(sorted((x-a,y-b)for x,y in T)))
   T=[(x+y,-x)for x,y in T]
 return min(out)
def ring(c):
 assert not c[0]%2 and not c[1]%2
 return neighbors(c)
def apex(c):
 R=ring(c);return {q for p in R for q in neighbors(p)if q not in R}
R=ring((0,0));A=apex((0,0));assert len(R)==len(A)==6 and not R&A and all(max(abs(x),abs(y))<=2 for x,y in A)
assert all(sum(p in neighbors(a)for p in R)==2 for a in A)
# If apex of one hex lies in another ring, ring centers differ by at most3 in each coordinate; test complete finite relative offsets.
for x,y in product(range(-4,5,2),repeat=2):
 if (x,y)!=(0,0) and ring((x,y))&A:assert ring((x,y))&R
# exact finite geometric capacity: all possible centers with apex intersects S have coordinates within +/-2.
def caphex(p):
 p=set(p);opts=[]
 for x in range((min(a for a,b in p)-2)//2*2,(max(a for a,b in p)+2)//2*2+2,2):
  for y in range((min(b for a,b in p)-2)//2*2,(max(b for a,b in p)+2)//2*2+2,2):
   r=ring((x,y));w=len(p&apex((x,y)))
   if w and not r&p:opts.append((r,w))
 best=0
 def rec(i,R,w):
  nonlocal best
  if i==len(opts):best=max(best,w);return
  rec(i+1,R,w);r,z=opts[i]
  if not r&R:rec(i+1,R|r,w+z)
 rec(0,set(),0)
 return best
import numpy as np
from itertools import combinations
from math import sqrt
S={canon({(1,0)}),canon({(0,1)}),canon({(1,1)})}
for n in range(1,7):
 D=1<<n;ss=np.arange(D*D);ors=[]
 for a in range(D):
  for b in range(a,D):
   if a.bit_count()+b.bit_count()==n:ors.append((a|(b<<n),b|(a<<n)))
 R=np.zeros((D*D,len(ors)))
 for i,(a,b)in enumerate(ors):R[a,i]=R[b,i]=1 if a==b else 1/sqrt(2)
 ops={}
 for i,j in combinations(range(2*n),2):
  f=((ss>>i)^(ss>>j))&1;ops[i,j]=R.T@((1-2*f)[:,None]*R/4+f[:,None]*R[ss^(f*((1<<i)|(1<<j)))]/2)
 out=[]
 for p in sorted(S):
  pat=tuple(int(y in neighbors(x))for x,y in combinations(p,2))
  edges=[(i,j)for(i,j),v in zip(combinations(range(n),2),pat)if v]
  ishex=n==6 and len(edges)==6 and all(sum(i in z for z in edges)==2 for i in range(n))
  g=-6 if ishex else caphex(p)
  Q=-sum(ops[i,i+n]for i in range(n))
  for i,j in edges:Q+=(ops[i,j]+ops[i+n,j+n]-ops[i,j+n]-ops[j,i+n])/2
  e=np.linalg.eigvalsh(Q)[0];out.append((e-.03365*g,e/n,pat,g,p))
 print(n,'worst',min(out),'all',[(e/n,v,g)for e,v,pat,g,p in sorted(out)],flush=True)
 S={canon(set(p)|{q})for p in S for x in p for q in neighbors(x)if q not in p}
