from itertools import combinations,product
from collections import defaultdict
import numpy as np
# literal integer triangular coordinates X=3x+s,Y=3y+s.
ring=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)]
def nn(a,b):
 x,y,s=a;i,j,t=b
 if s==t:return False
 if s:a,b=b,a;x,y,s=a;i,j,t=b
 return (i-x,j-y)in[(0,0),(-1,0),(0,-1)]
P=sorted(set(ring)|{b for a in ring for b in product(range(-2,3),range(-2,3),range(2))if nn(a,b)})
V=[(3*x+s,3*y+s)for x,y,s in P]
def norm(a,b):
 x,y=a[0]-b[0],a[1]-b[1];return x*x+y*y+x*y
def rotate(v):x,y=v;return -y,x+y
def dtrans(v,r,f):
 if f:v=v[::-1]
 for _ in range(r):v=rotate(v)
 return v
Rs=[]
for r,f in product(range(6),range(2)):
 for t in [(0,0),(1,1)]:
  a=dtrans((1,1),r,f);b=tuple((a[i]+t[i])%3 for i in range(2))
  if {t,b}=={(0,0),(1,1)}:Rs.append((r,f,t))
assert len(Rs)==12
def canon(m):
 # m consists of disjoint unordered pairs of site indices
 ans=[]
 for r,f,t in Rs:
  vv={i:tuple(a+b for a,b in zip(dtrans(V[i],r,f),t))for pair in m for i in pair}
  a=min(vv.values());a=(a[0]//3*3,a[1]//3*3)
  ans.append(tuple(sorted(tuple(sorted(tuple(x-y for x,y in zip(vv[i],a))for i in pair))for pair in m)))
 return min(ans)
autos=[]
for r,f,t in Rs:
 W=[tuple(a+b for a,b in zip(dtrans(v,r,f),t))for v in V]
 for u in V:
  delta=tuple(a-b for a,b in zip(u,W[0]))
  if any(a%3 for a in delta):continue
  w=[tuple(a+b for a,b in zip(v,delta))for v in W]
  if set(w)==set(V):autos.append(tuple(V.index(x)for x in w))
assert len(set(autos))==12
pairs=list(combinations(range(12),2))
def orbit(m):return {tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in m))for p in autos}
for typ,q in [('nn',3),('NNN',9)]:print(typ,sum(norm(V[i],V[j])==q for i,j in pairs))
for cap in [9,12,100]:
 E=[e for e in pairs if norm(V[e[0]],V[e[1]])<=cap]
 M={tuple(sorted((e,f)))for e,f in combinations(E,2)if not set(e)&set(f)}
 orbits=[]
 while M:
  m=min(M);o=orbit(m);assert o<=M and len({canon(x)for x in o})==1;M-=o;orbits.append(sorted(o))
 G=defaultdict(list)
 for o in orbits:G[canon(o[0])].append(o)
 print('cap',cap,'local',len(orbits),'global',len(G),'gauges',sum(len(x)-1 for x in G.values()),'sizes',[(len(v),[len(o)for o in v])for v in G.values()if len(v)>1][:20])
