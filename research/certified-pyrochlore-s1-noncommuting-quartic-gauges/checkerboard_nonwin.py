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

from itertools import combinations_with_replacement
from collections import Counter
import sympy as sp
V,p,res,G=checkerboard();auto=local_autos(V,p,G)
tet=[{V.index((a+i,b+j))for i,j in product(range(2),repeat=2)}for a,b in [(0,0),(1,1),(0,2),(-1,1)]]
counts=Counter(v for T in tet for v in T);core=sorted(v for v,k in counts.items()if k==2);outer=[tuple(sorted(T-set(core)))for T in tet];nodes=[(v,)for v in core]+outer
assert len(core)==4 and all(len(o)==2 for o in outer)
A=[]
for a in auto:
 A.append(tuple(nodes.index(tuple(sorted(a[v]for v in o)))for o in nodes))
assert len(set(A))==8
pairs=list(combinations(range(8),2))
M=set(combinations_with_replacement(pairs,2));orb=[]
while M:
 m=min(M);o={tuple(sorted(tuple(sorted((a[i],a[j])))for i,j in m))for a in A};assert o<=M;M-=o;orb.append(sorted(o))
def expand(m):
 C=Counter();e,f=m
 for i,j in product(nodes[e[0]],nodes[e[1]]):
  for k,l in product(nodes[f[0]],nodes[f[1]]):
   a,b=tuple(sorted((i,j))),tuple(sorted((k,l)))
   C[tuple(sorted((a,b)))]+=1
 return C
def orbcoeff(o):
 D=Counter()
 for m in o:D.update(expand(m))
 return D
def key(m):
 return ('square'if m[0]==m[1]else 'sym'if set(m[0])&set(m[1])else 'disjoint',canonical(m,V,p,G))
cols=[]
for o in orb:
 D=Counter()
 for m,k in orbcoeff(o).items():D[key(m)]+=k
 cols.append(D)
keys=sorted(set().union(*(set(d)for d in cols)))
B=sp.Matrix([[d.get(k,0)for d in cols]for k in keys]);N=B.nullspace()
print('effective nodes',nodes,'core',core,'outer',outer,'orbits',len(orb),'global keys',len(keys),'null',len(N))
for v in N:
 from math import lcm,gcd
 den=lcm(*(x.q for x in v));z=[int(x*den)for x in v];g=gcd(*z);z=[x//g for x in z]
 print('gauge',[(i,k,len(orb[i]),orb[i][0])for i,k in enumerate(z)if k])
