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

def ruby():
 D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1));K=7
 offs=[tuple(a+b for a,b in zip(D[i-1],D[i]))for i in range(6)]
 res=tuple(tuple(x%K for x in v)for v in offs)
 R=((0,-1),(1,1));J=((0,1),(1,0));G=[];A=I
 for _ in range(6):
  for B in(A,mul(A,J)):G.append((B,(0,0)))
  A=mul(R,A)
 rings=[(0,0),(1,0),(0,1)];Ts=[]
 for a,b in combinations(rings,2):
  d=tuple(y-x for x,y in zip(a,b));i=D.index(d)
  Ts.append({(a,i),(a,(i+1)%6),(b,(i+3)%6),(b,(i+4)%6)})
 P=sorted(set.union(*Ts));assert len(P)==9
 def coord(x):
  (a,b),i=x;u,v=offs[i];return K*a+u,K*b+v
 V=[coord(x)for x in P]
 def decode(v):
  for i,o in enumerate(offs):
   w=tuple(a-b for a,b in zip(v,o))
   if all(x%K==0 for x in w):return (tuple(x//K for x in w),i)
  raise ValueError(v)
 def typ(a,b):
  (x,i),(y,j)=decode(a),decode(b)
  if x==y:return 'ring'if (i-j)%6 in(1,5) else None
  d=tuple(v-u for u,v in zip(x,y))
  if d not in D:return None
  k=D.index(d)
  return 'inter'if i in(k,(k+1)%6)and j in((k+3)%6,(k+4)%6)else None
 edges={e:typ(V[e[0]],V[e[1]])for e in combinations(range(9),2)if typ(V[e[0]],V[e[1]])}
 assert list(edges.values()).count('ring')==6 and list(edges.values()).count('inter')==12
 # two shared sites per tet, exact core/outer, unique roles
 counts=defaultdict(int)
 for T in Ts:
  for z in T:counts[z]+=1
 cores={z for z,k in counts.items()if k==2}
 assert len(cores)==3 and all(k in(1,2)for k in counts.values())
 core=[];outer=[]
 for T in Ts:
  a=tuple(sorted(P.index(z)for z in T&cores));b=tuple(sorted(P.index(z)for z in T-cores))
  core.append(a);outer.append(b)
 return V,K,res,G,typ,P,core,outer
V,p,res,G,typ,P,core,outer=ruby();a,refs=gauges(V,p,res,G)
print('ruby',V,P,core,outer,len(G),len(a),len(refs),'pair',sum(len(b[0])==1 for b,c in refs))
print('old P1 global keys identical?',{canonical((e,),V,p,G)for e in core}=={canonical((e,),V,p,G)for e in outer})


import numpy as np,time,json,hashlib
from math import lcm
from fractions import Fraction as F
pairs=list(combinations(range(9),2))
M={tuple(sorted((e,f)))for e,f in combinations(pairs,2)if set(e)&set(f)}
orbs=[]
while M:
 m=min(M);o={tuple(sorted(tuple(sorted((a[i],a[j])))for i,j in m))for a in a};assert o<=M;M-=o;orbs.append(sorted(o))
X=defaultdict(list)
for o in orbs:
 k=canonical(o[0],V,p,G);assert all(canonical(z,V,p,G)==k for z in o)
 X[k].append(o)
refs2=[(v[0],o)for v in X.values()for o in v[1:]]
assert len(refs2)==3
# explicit typed convention: linear, square and symmetrized overlapping anticommutator.
C=defaultdict(F)
B=base_operator(V,typ,{'ring':F(1),'inter':F(2)})
for m,w in B.items():C[('linear',m)]+=w
v=[-194167,-48164,-156965,-123383,-123143]
assert {canonical((e,),V,p,G)for e in core}=={canonical((e,),V,p,G)for e in outer}
for q,sg in ((core,1),(outer,-1)):
 for e in q:
  C[('linear',(e,))]+=sg*(F(242,6000)-F(2,1000)+F(v[0],3000000))
  C[('square',(e,))]+=sg*(-F(2,1000)+F(v[1],3000000))
for k,(a0,b0)in zip(v[2:],refs2):
 assert all(len(m)==2 and len(set(m[0])&set(m[1]))==1 for m in a0+b0)
 assert len({canonical(m,V,p,G)for m in a0+b0})==1
 for m in a0:C[('sym',m)]-=F(k,10**6*len(a0))
 for m in b0:C[('sym',m)]+=F(k,10**6*len(b0))
C={k:w for k,w in C.items()if w}
K=defaultdict(F)
for (q,m),w in C.items():K[(q,canonical(m,V,p,G))]+=w
H=defaultdict(F)
for m,w in B.items():H[('linear',canonical(m,V,p,G))]+=w
assert {k:w for k,w in K.items()if w}==dict(H)
# independent literal finite ring graph cover and all affine symmetry image coefficients.
def finite(L):
 den=lcm(*(w.denominator for w in C.values()));CG=defaultdict(int)
 for A,t in G:
  W=[apply(A,z,t)for z in V]
  for x,y in product(range(L),repeat=2):
   im=[((a+p*x)%(p*L),(b+p*y)%(p*L))for a,b in W];assert len(set(im))==9
   for (q,m),w in C.items():
    z=tuple(sorted(tuple(sorted((im[i],im[j])))for i,j in m));CG[q,z]+=int(w*den)
 directions=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
 def s(x,y,i):
  u,v=tuple(a+b for a,b in zip(directions[i-1],directions[i]))
  return ((p*x+u)%(p*L),(p*y+v)%(p*L))
 E=defaultdict(int)
 for x,y in product(range(L),repeat=2):
  for j,(dx,dy)in enumerate(directions[:3]):
   tet=[s(x,y,j),s(x,y,(j+1)%6),s(x+dx,y+dy,(j+3)%6),s(x+dx,y+dy,(j+4)%6)]
   assert len(set(tet))==4
   for e in combinations(tet,2):E['linear',(tuple(sorted(e)),)]+=1
 assert len(E)==18*L*L and set(E.values())=={1}
 target={k:F(len(G)*L*L*den,6*L*L)for k in E}
 assert {k:w for k,w in CG.items()if w}==target
 print('literal exact periodic crossed-ruby cover',L,len(E),'PASS',flush=True)
for L in(4,6,8):finite(L)
def applydot(m,e):
 i,j=e;out={m:m[i]*m[j]}
 for d in (-1,1):
  z=list(m);z[i]+=d;z[j]-=d
  if abs(z[i])<=1 and abs(z[j])<=1:out[tuple(z)]=1
 return out
def compose(m,es):
 out={m:1}
 for e in es:
  b=defaultdict(int)
  for z,k in out.items():
   for y,a in applydot(z,e).items():b[y]+=k*a
  out=b
 return out
floor=F('-1.61255')
D=lcm(floor.denominator,*( (w/(2 if q=='sym'else 1)).denominator for (q,m),w in C.items()))
ss=[v for v in product((-1,0,1),repeat=9)if sum(v)==0];idx={v:i for i,v in enumerate(ss)};N=len(ss);assert N==3139
limit=sum(abs(int(w*D))*3**(1 if q=='linear'else 2)for (q,m),w in C.items())+abs(int(floor*D))
assert limit<2**40
A=np.zeros((N,N),dtype=np.int64)
for (q,m),w in C.items():
 if q=='linear':ops=[(m,w)]
 elif q=='square':ops=[(m*2,w)]
 else:
  assert q=='sym'and len(m)==2 and len(set(m[0])&set(m[1]))==1
  ops=[(m,w/2),(m[::-1],w/2)]
 for es,w0 in ops:
  k=w0*D;assert k.denominator==1;k=int(k)
  for j,z in enumerate(ss):
   for b,d in compose(z,es).items():A[idx[b],j]+=k*d
A[np.diag_indices(N)]-=int(floor*D)
assert np.array_equal(A,A.T)
print('exact matrix',N,'D',D,'Hsha',hashlib.sha256(A.astype('<i8').tobytes()).hexdigest(),'terms',len(C),'bound',limit,flush=True)
t0=time.monotonic()
R=1<<15; reserve=max(1,D//50000)
assert int(np.abs(A).max())*R*R<2**61
L=np.rint(np.linalg.cholesky(A.astype(float)-reserve*np.eye(N))*R)
assert np.isfinite(L).all()and np.max(np.abs(L))<2**30
L=L.astype(np.int64)
nr=[sum(int(x)**2 for x in row)for row in L]
assert max(nr)<2**61
# Exact signed integer dot products; Cauchy guards every absolute accumulation including partial sums.
print('proposal done',time.monotonic()-t0,'maxnorm',max(nr),flush=True)
E=A*R*R-L@L.T
assert np.array_equal(E,E.T)and int(np.abs(E).max())*N<2**62
diag=E.diagonal();margin=diag-(np.abs(E).sum(axis=1)-np.abs(diag))
print('Gersh margin',int(margin.min()),'reserve',reserve,'R',R,'seconds',time.monotonic()-t0,flush=True)
assert int(margin.min())>=0
print('PASS exact all Mz0 and typed noncommuting sym gauge; physical floor',str(floor),'raw',str(4*floor),flush=True)
