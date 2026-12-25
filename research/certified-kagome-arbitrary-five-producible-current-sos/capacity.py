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
from itertools import combinations,permutations
def cp(p):
 A=[[int(v in neighbors(u))for v in p]for u in p];n=len(p);colors=[(r.count(1),0)for r in A];bins=[[i for i in range(n)if colors[i]==b]for b in sorted(set(colors))]
 return min(tuple(A[q[i]][q[j]]for i,j in combinations(range(n),2))for pp in product(*(permutations(b)for b in bins))for q in [sum(pp,())])
S={canon({(1,0)}),canon({(0,1)}),canon({(1,1)})}
for n in range(1,7):
 out={}
 for p in S:
  pat=cp(p);ishex=n==6 and sum(pat)==6 and all(sum(v in neighbors(u)for v in p)==2 for u in p)
  g=-6 if ishex else caphex(p)
  out[pat]=max(g,out.get(pat,-100))
 print(n,len(S),out)
 S={canon(set(p)|{q})for p in S for x in p for q in neighbors(x)if q not in p}
