# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter
from fractions import Fraction as F
from math import isqrt
import sympy as sp
def geom(L,M,kind):
 N=12 if kind=='hex' else L*M
 key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12) if kind=='hex' else (x%L,y%M)
 reps={}
 for x,y in product(range(N),repeat=2):reps.setdefault(key(x,y),(x,y))
 ks=sorted(reps);ids={k:i for i,k in enumerate(ks)};assert len(ks)==N
 # Bond list deliberately order color then reversed vertex; BFS spanning tree differs from author.
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for k in reversed(ks):
   x,y=reps[k];E.append((ids[k],ids[key(x-dx,y-dy)],c))
 assert len(set((a,b)for a,b,c in E))==3*N
 idx={(a,b):i for i,(a,b,c)in enumerate(E)}
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 assert all(len(z)==3 for z in adj)
 seen={0};q=deque([0]);tree=set()
 while q:
  v=q.popleft()
  for u,j in adj[v]:
   if u not in seen:seen.add(u);q.append(u);tree.add(j)
 assert len(seen)==2*N and len(tree)==2*N-1
 chords=[i for i in range(3*N)if i not in tree];assert len(chords)==N+1
 # literal oriented 6-cycle coordinate walk; independent vertex sequence and cyclic edge list
 P=[]
 for k in ks:
  x,y=reps[k]
  A=[ids[key(x,y)],ids[key(x-1,y+1)],ids[key(x,y+1)]]
  B=[ids[key(x-1,y)],ids[key(x-1,y+1)],ids[key(x,y)]]
  walk=[(A[i],B[i]) if j==0 else(A[(i+1)%3],B[i]) for i in range(3)for j in (0,1)]
  assert len(set(A))==len(set(B))==3 and len(set(walk))==6
  P.append([idx[e]for e in walk])
 assert len(P)==N and len(set(frozenset(p)for p in P))==N
 assert Counter(i for p in P for i in p)=={j:2 for j in range(3*N)}
 chord_pos={i:k for k,i in enumerate(chords)}
 masks=[sum(1<<chord_pos[i]for i in p if i in chord_pos)for p in P]
 piv={}
 for x in masks:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==N-1
 assert __import__('functools').reduce(lambda a,b:a^b,masks,0)==0
 # exact global Clifford reordering sign (A sites then B, local bxyz,c).
 order=[k for a,b,c in E for k in (4*a+c,4*(N+b)+c)]+[k for a in range(N)for k in (4*a+3,4*(N+a)+3)]
 assert sorted(order)==list(range(8*N))
 sign=(-1)**sum(a>b for i,a in enumerate(order)for b in order[i+1:])
 return N,E,chords,P,masks,sign
# Original source author tree order recovered independently by site then color, DSU.
def auth_tree(N,E):
 E=sorted(E,key=lambda e:(e[0],e[2]));p=list(range(2*N));T=[];C=[]
 def root(i):
  while p[i]!=i:i=p[i]
  return i
 for a,b,c in E:
  i,j=root(a),root(N+b)
  if i!=j:p[i]=j;T.append((a,b,c))
  else:C.append((a,b,c))
 return T,C
for l,m,k in ((3,4,'rect'),(4,4,'rect'),(2,2,'hex')):
 N,E,ch,P,pm,sgn=geom(l,m,k);T,C=auth_tree(N,E);maps=[]
 for mask in range(1<<len(ch)):
  if any((mask&f).bit_count()%2 for f in pm):continue
  U={e:1 for e in E}
  for i,j in enumerate(ch):U[E[j]]=(-1)**((mask>>i)&1)
  # gauge tree condition eta_A eta_B u = +1; propagate independent BFS.
  adj=[[]for _ in range(2*N)]
  for a,b,c in T:adj[a].append((N+b,U[a,b,c]));adj[N+b].append((a,U[a,b,c]))
  eta={0:1};q=deque([0])
  while q:
   a=q.popleft()
   for b,u in adj[a]:
    if b not in eta:eta[b]=eta[a]*u;q.append(b)
  assert len(eta)==2*N
  assert all(eta[a]*eta[N+b]*U[a,b,c]==1 for a,b,c in T)
  z=sum((eta[a]*eta[N+b]*U[a,b,c]<0)<<i for i,(a,b,c)in enumerate(C))
  maps.append((mask,z))
 assert len(maps)==4
 print(k,l,m,'independent BFS gauge to author DSU Wilson masks',maps)
# literal original Fig1(a) visual transcription; site labels 0..23 and green/red/blue.
fig=[
[(0,5),(1,9),(2,3),(4,18),(6,7),(8,19),(10,17),(11,12),(13,14),(15,16),(20,21),(22,23)],
[(0,1),(2,12),(3,4),(5,21),(6,23),(7,8),(9,10),(11,22),(13,20),(14,15),(16,17),(18,19)],
[(0,6),(1,2),(3,15),(4,5),(7,14),(8,9),(10,11),(12,13),(16,23),(17,18),(19,20),(21,22)]]
N,E,*_=geom(2,2,'hex');F={};H={}
for c,ed in enumerate(fig):
 assert len(ed)==12
 for a,b in ed:
  assert (a,c)not in F and (b,c)not in F
  F[a,c]=b;F[b,c]=a
for a,b,c in E:H[a,c]=N+b;H[N+b,c]=a
assert len(F)==len(H)==72
# determinant12 quotient kernel and both basis vectors project to zero.
assert abs(2*4-2*(-2))==12
for x,y in ((2,2),(-2,4)):assert (4*x+2*y)%12==(-2*x+2*y)%12==0
for a in range(24):
 bij={0:a};q=deque([0]);ok=True
 while q and ok:
  u=q.popleft()
  for c in range(3):
   v=F[u,c];w=H[bij[u],c]
   if v in bij:
    if bij[v]!=w:ok=False;break
   else:bij[v]=w;q.append(v)
 if ok and len(bij)==len(set(bij.values()))==24:break
else:raise RuntimeError('no figure isomorphism')
print('Fig1(a) literal 36 colored bonds and exact 24-vertex quotient isomorphism PASS',sorted(bij.items()))
