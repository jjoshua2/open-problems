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

from scipy.sparse import coo_matrix,csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import linprog,minimize
import time,json
states=np.array([sum(1<<i for i in z)for z in combinations(range(12),6)],dtype=np.int64);index={int(k):i for i,k in enumerate(states)};D=len(states)
def pairmat(e):
 i,j=e;f=((states>>i)^(states>>j))&1
 r=np.flatnonzero(f);c=[index[int(states[k]^(1<<i)^(1<<j))]for k in r]
 return coo_matrix((np.r_[np.full(len(r),.5),(1-2*f)*.25],(np.r_[r,np.arange(D)],np.r_[c,np.arange(D)])),shape=(D,D)).tocsr()
pm={e:pairmat(e)for e in pairs}
E=set((e,)for e in pairs)
M={tuple(sorted((e,f)))for e,f in combinations(pairs,2)if not set(e)&set(f)}
def grouping(M):
 orbits=[]
 while M:
  m=min(M);o=orbit(m);assert o<=M and len({canon(x)for x in o})==1;M-=o;orbits.append(sorted(o))
 G=defaultdict(list)
 for o in orbits:G[canon(o[0])].append(o)
 return G
def mat(m):
 if len(m)==1:return pm[m[0]]
 return pm[m[0]]@pm[m[1]]
def av(o):return sum(mat(m)for m in o)/len(o)
gauges=[];refs=[]
for family in (grouping(E),grouping(M)):
 for k,oo in family.items():
  for o in oo[1:]:
   gauges.append(av(o)-av(oo[0]));refs.append([oo[0],o])
print('gauges',len(gauges),'dim',D,flush=True)
base=[sum(pm[e]for e in pairs if norm(V[e[0]],V[e[1]])==q)/sum(norm(V[e[0]],V[e[1]])==q for e in pairs)for q in (3,9)]
for g in (.25,.3):
 H0=1.5*base[0]+3*g*base[1];N=len(gauges);cuts=[];best=(-1e9,None);v=np.zeros(N);t0=time.time()
 # objective from 6 lowest eigenvectors; LP tangent envelope with group coefficients bounded.
 for it in range(220):
  H=H0.copy()
  for a,A in zip(v,gauges):
   if abs(a)>1e-12:H=H+a*A
  es,vs=eigsh(H,k=6,which='SA',tol=1e-10,maxiter=5000,v0=np.random.default_rng(1729).normal(size=D));ix=np.argsort(es);es=es[ix];vs=vs[:,ix]
  if es[0]>best[0]:best=(float(es[0]),v.copy().tolist());print('BEST',g,it,best,flush=True)
  for j in range(6):
   u=vs[:,j];cuts.append((float(u@(H0@u)),[float(u@(A@u))for A in gauges]))
  lp=linprog([0]*N+[-1],A_ub=[[-x for x in sl]+[1]for base,sl in cuts],b_ub=[base for base,sl in cuts],bounds=[(-1,1)]*N+[(None,None)],method='highs');assert lp.success
  if it%10==0:print('round',g,it,es[0],lp.x[-1],time.time()-t0,flush=True)
  if lp.x[-1]-best[0]<5e-6:break
  v=lp.x[:-1]
 print('RESULT',json.dumps({'g':g,'best':best,'gauge_refs':refs,'pts':P,'upper_prop':lp.x[-1]}),flush=True)
