"""Reusable translated-zero disjoint SU(2)-scalar motif generator.
Lattice coordinates are integer, period p, affine symmetry representatives (2x2 integer matrix,t).
The caller supplies exact site residues and literal physical interaction types. The code checks
closure on the residue torus, affine equivalence and exact coefficient cancellation. No optimizer.
"""
from itertools import combinations,product
from fractions import Fraction as F
from collections import defaultdict
def apply(A,v,t=(0,0)):return (A[0][0]*v[0]+A[0][1]*v[1]+t[0],A[1][0]*v[0]+A[1][1]*v[1]+t[1])
def mul(A,B):return tuple(tuple(sum(A[i][k]*B[k][j]for k in range(2))for j in range(2))for i in range(2))
I=((1,0),(0,1))
def group_check(p,res,G):
 assert len(set(G))==len(G) and (I,(0,0))in G
 for A,t in G:
  assert abs(A[0][0]*A[1][1]-A[0][1]*A[1][0])==1
  assert {tuple(x%p for x in apply(A,v,t))for v in res}==set(res)
  for B,u in G:
   C=mul(A,B);v=tuple(x%p for x in apply(A,u,t));assert (C,v)in G
def canonical(m,V,p,G):
 ans=[]
 for A,t in G:
  vv={i:apply(A,V[i],t)for pair in m for i in pair}
  z=min(vv.values());z=tuple(x//p*p for x in z)
  ans.append(tuple(sorted(tuple(sorted(tuple(a-b for a,b in zip(vv[i],z))for i in pair))for pair in m)))
 return min(ans)
def local_autos(V,p,G):
 out=set()
 for A,t in G:
  W=[apply(A,v,t)for v in V]
  for u in V:
   d=tuple(a-b for a,b in zip(u,W[0]))
   if any(a%p for a in d):continue
   w=[tuple(a+b for a,b in zip(v,d))for v in W]
   if set(w)==set(V):out.add(tuple(V.index(x)for x in w))
 assert out
 return sorted(out)
def groups(V,p,G,autos,M):
 M=set(M);out=defaultdict(list)
 while M:
  m=min(M)
  assert len({i for pair in m for i in pair})==2*len(m)
  o={tuple(sorted(tuple(sorted((a[i],a[j])))for i,j in m))for a in autos}
  assert o<=M
  k=canonical(m,V,p,G);assert all(canonical(z,V,p,G)==k for z in o)
  M-=o;out[k].append(sorted(o))
 return dict(out)
def gauges(V,p,res,G,orders=(1,2),edge_subset=None):
 group_check(p,res,G);autos=local_autos(V,p,G)
 pairs=list(combinations(range(len(V)),2))if edge_subset is None else sorted(edge_subset)
 refs=[]
 for k in orders:
  M={tuple(sorted(ms))for ms in combinations(pairs,k)if len({i for pair in ms for i in pair})==2*k}
  for C,oo in groups(V,p,G,autos,M).items():
   for o in oo[1:]:
    a=oo[0];assert all(canonical(m,V,p,G)==C for m in a+o)
    refs.append((a,o))
 return autos,refs
def add_gauge(C,reference,weight,V,p,G):
 a,b=reference;assert a and b and len({canonical(m,V,p,G)for m in a+b})==1
 for m in a:C[m]=C.get(m,F(0))-F(weight,len(a))
 for m in b:C[m]=C.get(m,F(0))+F(weight,len(b))
 return C
def global_coeff(C,V,p,G):
 out=defaultdict(F)
 for m,w in C.items():out[canonical(m,V,p,G)]+=w
 return {k:w for k,w in out.items()if w}
def finite_average(C,V,p,G,L):
 # pL periodic coordinate box; exact aggregate operator-expression dictionary.
 out=defaultdict(F)
 for A,t in G:
  W=[apply(A,v,t)for v in V]
  for x,y in product(range(L),repeat=2):
   im=[((a+p*x)%(p*L),(b+p*y)%(p*L))for a,b in W]
   assert len(set(im))==len(V)
   for m,w in C.items():
    z=tuple(sorted(tuple(sorted((im[i],im[j])))for i,j in m));out[z]+=F(w,len(G)*L*L)
 return {k:w for k,w in out.items()if w}
def honeycomb():
 ring=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)]
 def nn(a,b):
  x,y,s=a;i,j,t=b
  if s==t:return False
  if s:a,b=b,a;x,y,s=a;i,j,t=b
  return (i-x,j-y)in[(0,0),(-1,0),(0,-1)]
 P=sorted(set(ring)|{b for a in ring for b in product(range(-2,3),range(-2,3),range(2))if nn(a,b)})
 V=[(3*x+s,3*y+s)for x,y,s in P]
 R=((0,-1),(1,1));J=((0,1),(1,0));G=[];A=I
 for _ in range(6):
  for B in (A,mul(A,J)):
   for t in [(0,0),(1,1)]:
    if {tuple(x%3 for x in apply(B,v,t))for v in ((0,0),(1,1))}=={(0,0),(1,1)}:G.append((B,t))
  A=mul(R,A)
 return V,3,((0,0),(1,1)),G
def checkerboard():
 P=sorted({(a+i,b+j)for a,b in[(0,0),(1,1),(0,2),(-1,1)]for i,j in product(range(2),repeat=2)})
 R=((0,-1),(1,0));J=((0,1),(1,0));A=I;G=[]
 for _ in range(4):
  for B in (A,mul(A,J)):
   for t in product(range(2),repeat=2):
    # image lower-left of crossed unit square at origin has even parity;
    # signed permutation and affine shift preserves all parity classes of plaquettes.
    images=[apply(B,v,t)for v in product(range(2),repeat=2)]
    if (min(v[0]for v in images)+min(v[1]for v in images))%2==0:G.append((B,t))
  A=mul(R,A)
 return P,2,tuple(product(range(2),repeat=2)),G
def honey_type(a,b):
 x,y=a[0]-b[0],a[1]-b[1];q=x*x+y*y+x*y
 return 'NN'if q==3 else 'NNN'if q==9 else None
def checker_type(a,b):
 dx,dy=abs(a[0]-b[0]),abs(a[1]-b[1])
 if dx+dy==1:return 'edge'
 if dx==dy==1 and (min(a[0],b[0])+min(a[1],b[1]))%2==0:return 'diagonal'
 return None
def base_operator(V,typ,weights):
 C={}
 for key,w in weights.items():
  E=[e for e in combinations(range(len(V)),2)if typ(V[e[0]],V[e[1]])==key]
  assert E
  for e in E:C[(e,)]=F(w,len(E))
 return C
def controls():
 V,p,res,G=honeycomb();a,refs=gauges(V,p,res,G)
 assert len(a)==12 and len(refs)==13
 B=base_operator(V,honey_type,{'NN':F(3,2),'NNN':F(9,10)})
 C=dict(B)
 for i,r in enumerate(refs):add_gauge(C,r,F(i+1,19),V,p,G)
 assert global_coeff(B,V,p,G)==global_coeff(C,V,p,G)
 for L in (7,8):
  A=finite_average(C,V,p,G,L);assert A==finite_average(B,V,p,G,L)
  # independent literal actual physical bonds and weights, not just cancellation relative to base
  D={}
  def s(x,y,k):return ((3*x+k)%(3*L),(3*y+k)%(3*L))
  for x,y in product(range(L),repeat=2):
   for dx,dy in ((0,0),(-1,0),(0,-1)):D[(tuple(sorted((s(x,y,0),s(x+dx,y+dy,1)))),)]=F(1,2*L*L)
   for k in (0,1):
    for dx,dy in ((1,0),(0,1),(1,-1)):D[(tuple(sorted((s(x,y,k),s(x+dx,y+dy,k)))),)]=F(3,20*L*L)
  assert A==D
  print('honeycomb exact literal cover',L,len(D))
 # adversarial similar distance but incongruent motif and signed mismatch must fail
 bad=refs[0][0];different=next(o for o,_ in refs if canonical(o[0],V,p,G)!=canonical(bad[0],V,p,G))
 try:add_gauge({},(bad,different),F(1),V,p,G)
 except AssertionError:pass
 else:raise AssertionError('noncongruent accepted')
 C=dict(B);add_gauge(C,refs[0],F(1),V,p,G);assert global_coeff(C,V,p,G)==global_coeff(B,V,p,G)
 C[refs[0][0][0]]+=F(1,100);assert global_coeff(C,V,p,G)!=global_coeff(B,V,p,G)
 V,p,res,G=checkerboard();a,refs=gauges(V,p,res,G)
 print('checkerboard',len(V),len(G),len(a),len(refs),'pair',sum(len(b[0])==1 for b,c in refs))
 B=base_operator(V,checker_type,{'edge':F(2),'diagonal':F(1)})
 C=dict(B)
 for i,r in enumerate(refs):add_gauge(C,r,F(i+1,37),V,p,G)
 assert global_coeff(B,V,p,G)==global_coeff(C,V,p,G)
 for L in (3,4):
  A=finite_average(C,V,p,G,L);D={};n=2*L
  def s(x,y):return (x%n,y%n)
  for x,y in product(range(n),repeat=2):
   for dx,dy in ((1,0),(0,1)):D[(tuple(sorted((s(x,y),s(x+dx,y+dy)))),)]=F(1,n*n)
   if (x+y)%2==0:
    for a,b in [((x,y),(x+1,y+1)),((x+1,y),(x,y+1))]:D[(tuple(sorted((s(*a),s(*b)))),)]=F(1,n*n)
  assert A==D
  print('checkerboard exact literal periodic cover',n,len(D))

import numpy as np,time,json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import linprog
V,p,res,G=checkerboard();a,refs=gauges(V,p,res,G)
B=base_operator(V,checker_type,{'edge':F(2),'diagonal':F(1)})
n=len(V);ss=np.array([sum(1<<i for i in z)for z in combinations(range(n),n//2)],dtype=np.int64);ix={int(k):i for i,k in enumerate(ss)};D=len(ss)
def pairmat(e):
 i,j=e;f=((ss>>i)^(ss>>j))&1;r=np.flatnonzero(f);c=[ix[int(ss[k]^(1<<i)^(1<<j))]for k in r]
 return coo_matrix((np.r_[np.full(len(r),.5),(1-2*f)*.25],(np.r_[r,np.arange(D)],np.r_[c,np.arange(D)])),shape=(D,D)).tocsr()
pm={e:pairmat(e)for e in combinations(range(n),2)}
def mat(m):return pm[m[0]] if len(m)==1 else pm[m[0]]@pm[m[1]]
def av(o):return sum(mat(m)for m in o)/len(o)
H0=sum(float(w)*mat(m)for m,w in B.items())
GS=[av(b)-av(a)for a,b in refs];N=len(GS);assert N==28
for mode in (4,28):
 cuts=[];v=np.zeros(mode);best=(-1e9,None);t0=time.time();GG=GS[:mode]
 for it in range(200):
  H=H0.copy()
  for w,A in zip(v,GG):
   if abs(w)>1e-12:H=H+w*A
  es,vs=eigsh(H,k=8,which='SA',tol=1e-9,maxiter=5000,v0=np.random.default_rng(1729).normal(size=D));ixs=np.argsort(es);es=es[ixs];vs=vs[:,ixs]
  if es[0]>best[0]:best=(float(es[0]),v.copy().tolist())
  for j in range(8):
   u=vs[:,j];cuts.append((float(u@(H0@u)),[float(u@(A@u))for A in GG]))
  lp=linprog([0]*mode+[-1],A_ub=[[-x for x in sl]+[1]for b,sl in cuts],b_ub=[b for b,sl in cuts],bounds=[(-1,1)]*mode+[(None,None)],method='highs');assert lp.success
  if it%20==0:print('round',mode,it,'min',es[0],'best',best[0],'LP',lp.x[-1],time.time()-t0,flush=True)
  if lp.x[-1]-best[0]<1e-5:break
  v=lp.x[:-1]
 print('RESULT',mode,json.dumps({'best':best,'upper_prop':lp.x[-1]}),flush=True)
