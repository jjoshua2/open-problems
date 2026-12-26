from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter,defaultdict
import sympy as sp
unit=[tuple(int(i==j)for i in range(4))for j in range(4)]
core=unit
outer=[tuple(tuple(2*a-b for a,b in zip(unit[i],unit[j]))for j in range(4)if j!=i)for i in range(4)]
V=core+[v for group in outer for v in group]
nodes=[(i,)for i in range(4)]+[tuple(V.index(v)for v in group)for group in outer]
def canonical(m):
 ans=[]
 for p in permutations(range(4)):
  for inv in (1,-1):
   W={i:tuple(inv*V[i][j]+(2 if inv==-1 and k==0 else 0)for k,j in enumerate(p))for e in m for i in e}
   z=min(W.values());a=tuple(x//2*2 for x in z);assert sum(a)==0
   ans.append(tuple(sorted(tuple(sorted(tuple(x-y for x,y in zip(W[j],a))for j in e))for e in m)))
 return min(ans)
P=[tuple(p)+tuple(i+4 for i in p)for p in permutations(range(4))]
pairs=list(combinations(range(8),2));M=set(combinations_with_replacement(pairs,2));orb=[]
while M:
 m=min(M);o={tuple(sorted(tuple(sorted((a[i],a[j])))for i,j in m))for a in P};assert o<=M;M-=o;orb.append(sorted(o))
def expand(m):
 C=Counter();a,b=m
 for i,j in product(nodes[a[0]],nodes[a[1]]):
  for k,l in product(nodes[b[0]],nodes[b[1]]):
   C[tuple(sorted((tuple(sorted((i,j))),tuple(sorted((k,l))))))]+=1
 return C
def key(m):return ('square'if m[0]==m[1]else 'sym'if set(m[0])&set(m[1])else 'disjoint',canonical(m))
cols=[]
for o in orb:
 D=Counter()
 for m in o:
  for z,k in expand(m).items():D[key(z)]+=k
 cols.append(D)
keys=sorted(set().union(*(set(d)for d in cols)));A=sp.Matrix([[d.get(k,0)for d in cols]for k in keys]);N=A.nullspace()
print('pyrochlore effective nodes',nodes,'orbits',len(orb),'global keys',len(keys),'null',len(N))
for v in N:
 from math import lcm,gcd
 den=lcm(*(x.q for x in v));z=[int(x*den)for x in v];g=gcd(*z);z=[x//g for x in z]
 print('gauge',[(i,k,len(orb[i]),orb[i][0])for i,k in enumerate(z)if k])

import numpy as np,time,json
from scipy.sparse import coo_matrix,identity
from scipy.sparse.linalg import eigsh
from scipy.optimize import linprog
from math import lcm,gcd
glist=[]
for v in N:
 den=lcm(*(x.q for x in v));z=[int(x*den)for x in v];g=gcd(*z);z=[x//g for x in z];glist.append(z)
def build(abc):
 sp0=[1]*4+list(abc);width=np.array([2*a+1 for a in sp0],dtype=np.int64)
 st=np.array([x for x in product(*(range(-a,a+1)for a in sp0))if sum(x)==0],dtype=np.int16);n=len(st);stride=np.cumprod(np.r_[width[1:],1][::-1])[::-1]//np.r_[width[1:],1] # easier explicit
 stride=np.array([int(np.prod(width[i+1:]))for i in range(8)],dtype=np.int64)
 ids=(st+np.array(sp0))@stride;assert np.all(ids[1:]>ids[:-1])
 M={}
 def pair(e):
  if e in M:return M[e]
  a,b=e;r=[np.arange(n)];c=[np.arange(n)];v=[(st[:,a]*st[:,b]).astype(float)]
  for d in(-1,1):
   ok=(np.abs(st[:,a]+d)<=sp0[a])&(np.abs(st[:,b]-d)<=sp0[b]);q=np.flatnonzero(ok);m=st[q]
   si=ids[q]+d*(stride[a]-stride[b]);p=np.searchsorted(ids,si);assert np.array_equal(ids[p],si)
   r.append(p);c.append(q);v.append(.5*np.sqrt((sp0[a]*(sp0[a]+1)-m[:,a]*(m[:,a]+d))*(sp0[b]*(sp0[b]+1)-m[:,b]*(m[:,b]-d))))
  M[e]=coo_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=(n,n)).tocsr();return M[e]
 A=sum(pair(e)for e in combinations(range(4),2))
 B=sum(pair((i,4+i))for i in range(4))
 C=identity(n,format='csr')*sum(a*(a+1)/2-3 for a in abc)
 H0=(1364*A+438*B+200*C)/5280
 def symprod(m):
  a,b=map(pair,m);return (a@b+b@a)*.5
 G=[]
 for z in glist:G.append(sum(k*symprod(m)for k,o in zip(z,orb)if k for m in o))
 return abc,H0,[A-.5*C,B-C]+G
critical=[(1,1,1,1),(1,1,1,2),(1,1,2,2),(1,2,2,2),(2,2,2,2),(0,1,1,1),(0,1,2,2),(2,2,2,3),(3,3,3,3)]
A=[build(abc)for abc in critical];print('built',[(abc,H.shape[0])for abc,H,G in A],flush=True)
t0=time.monotonic();cuts=[];v=np.zeros(4);best=(-100,None);rng=np.random.default_rng(771)
for rnd in range(32):
 vals=[]
 for abc,H0,G in A:
  H=H0.copy()
  for x,L in zip(v,G):
   if abs(x)>1e-13:H=H+x*L
  es,vs=eigsh(H,k=3,which='SA',tol=1e-8,v0=rng.normal(size=H.shape[0]));ix=np.argsort(es);es=es[ix];vs=vs[:,ix];vals.append((es[0],abc))
  for j in range(3):
   u=vs[:,j];cuts.append((float(u@(H0@u)),[float(u@(L@u))for L in G]))
 q=min(vals)
 if q[0]>best[0]:best=(float(q[0]),v.copy().tolist())
 lp=linprog([0]*4+[-1],A_ub=[[-x for x in sl]+[1]for b,sl in cuts],b_ub=[b for b,sl in cuts],bounds=[(-.06,.06),(-.06,.06),(-.03,.03),(-.03,.03),(None,None)],method='highs');assert lp.success
 print('round',rnd,q,'best',best,'LP',lp.x[-1], 'sec',time.monotonic()-t0,flush=True)
 if lp.x[-1]-best[0]<2e-5 or time.monotonic()-t0>80:break
 v=lp.x[:-1]
print('BEST',best,flush=True)
if best[0]>-1.646:
 del A
 vals=[]
 for abc in combinations_with_replacement(range(4),4):
  _,H,G=build(abc)
  for x,L in zip(best[1],G):H=H+x*L
  e=eigsh(H,k=1,which='SA',tol=1e-8,v0=rng.normal(size=H.shape[0]),return_eigenvectors=False)[0]
  vals.append((float(e),abc));print('all',abc,float(e),flush=True)
 print('FULL',min(vals),best,flush=True)
