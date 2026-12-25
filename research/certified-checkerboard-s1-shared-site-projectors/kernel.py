from fractions import Fraction as F
from itertools import product, combinations
from math import comb, factorial
import sympy as sp

import json
U=F(-305319811,200000000)
L=F(-4089,2500)
MU=4*(U+2);ML=4*(L+2)
# Literal checkerboard, crossed squares at x+y even; all six edges counted once.
for X,Y in ((4,4),(6,8),(8,12),(10,6)):
 sites=set(product(range(X),range(Y)))
 tetra={ (x,y):frozenset(((x,y),((x+1)%X,y),(x,(y+1)%Y),((x+1)%X,(y+1)%Y))) for x,y in sites if (x+y)%2==0}
 incidence={p:[] for p in sites}
 edges=[]
 for t,g in tetra.items():
  for p in g:incidence[p].append(t)
  edges+=list(map(frozenset,combinations(g,2)))
 assert len(edges)==len(set(edges))==3*X*Y
 assert all(len(v)==2 for v in incidence.values())
 pairs=[frozenset(v) for v in incidence.values()]
 assert len(set(pairs))==len(sites)
 assert all(len(tetra[a]&tetra[b])==1 for a,b in map(tuple,pairs))
 assert all(sum(t in p for p in pairs)==4 for t in tetra)
 # Two-center color by x parity; disjoint tetra each cover all sites.
 for r in [0,1]:
  assert sorted(p for (x,y),g in tetra.items() if x%2==r for p in g)==sorted(sites)
print('geometry PASS')
def mat(a,b):
 js=[1,a,b];basis=[ks for ks in product(*(range(2*j+1) for j in js)) if sum(ks)==sum(js)]
 n=len(basis);ind={k:i for i,k in enumerate(basis)}
 G=sp.diag(*(__import__('math').prod(comb(2*j,k)for j,k in zip(js,ks)) for ks in basis))
 def cas(p,q):
  H=sp.zeros(n)
  for i,ks in enumerate(basis):
   j,k=js[p],js[q];mp,mq=ks[p]-j,ks[q]-k
   H[i,i]=j*(j+1)+k*(k+1)+2*mp*mq
   for r,s in ((p,q),(q,p)):
    if ks[r]<2*js[r] and ks[s]>0:
     a0=list(ks);a0[r]+=1;a0[s]-=1
     H[ind[tuple(a0)],i]=(ks[r]+1)*(2*js[s]-ks[s]+1)
  assert G*H==H.T*G
  return H
 def proj(C,a):
  ss=list(range(abs(a-1),a+2)); P=[]
  for s in range(5):
   A=sp.eye(n) if s in ss else sp.zeros(n)
   if s in ss:
    for t in ss:
     if t!=s:A=A*(C-t*(t+1)*sp.eye(n))/(s*(s+1)-t*(t+1))
   assert A*A==A and G*A==A.T*G
   P.append(A)
  assert sum(P,sp.zeros(n))==sp.eye(n)
  assert sum((s*(s+1)*P[s] for s in range(5)),sp.zeros(n))==C
  return P
 A,B=cas(0,1),cas(0,2);P,Q=proj(A,a),proj(B,b)
 # direct sum of integer total spin spaces, each contains Mz0.
 return G,A+B,[P[s]+Q[s] for s in range(5)]
blocks={(a,b):mat(a,b)for a in range(4)for b in range(a,4)}
print('sectors',[(k,G.rows)for k,(G,C,P)in blocks.items()])


# Exact no-triplet class: local joint kernel and Casimir lower 16/3.
for (a,b),(G,C,P) in blocks.items():
 K=P[1].nullspace()
 if not K:print(a,b,'EMPTY KERNEL');continue
 Q=sp.Matrix.hstack(*K)
 assert P[1]*Q==sp.zeros(G.rows,Q.cols)
 A=Q.T*G*(C-sp.Rational(16,3)*sp.eye(G.rows))*Q
 assert A==A.T
 for i in range(A.rows):
  d=A[i,i];assert d>=0,(a,b,i,d)
  if d==0:assert all(A[i,j]==0 for j in range(i+1,A.rows));continue
  for j in range(i+1,A.rows):
   for k in range(j,A.rows):
    A[j,k]-=A[i,j]*A[i,k]/d;A[k,j]=A[j,k]
 print(a,b,'kernel',Q.cols,'remaining pivots',list(A.diagonal()))
print('NO TRIPLET Csum >=16/3 EXACT')
