from fractions import Fraction as F
from itertools import product, combinations
from math import comb, factorial
import sympy as sp
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import eigvalsh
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
 G=sp.diag(*(int(np.prod([comb(2*j,k)for j,k in zip(js,ks)])) for ks in basis))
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
def tosym(G,H):
 g=np.sqrt(np.array(G.diagonal(),dtype=float).ravel())
 m=np.array(H,dtype=float)
 W=g[:,None]*m/g[None,:]
 assert np.max(np.abs(W-W.T))<1e-10
 return W
num={k:(tosym(G,C),[tosym(G,p)for p in P])for k,(G,C,P)in blocks.items()}
def screen(weights,mu):
 W=[(C,sum(w*p for w,p in zip(weights,P)))for C,P in num.values()]
 def cost(lam):return max(eigvalsh(A-lam*C,subset_by_index=[len(A)-1,len(A)-1])[0] for C,A in W)/2+lam*float(mu)
 o=minimize_scalar(cost,bounds=(0,1.5),method='bounded',options=dict(xatol=1e-10))
 lam=round(o.x*1000000)/1000000
 if cost(0)<cost(lam):lam=0
 c=2*(cost(lam)-lam*float(mu))
 return lam,c,c/2+lam*float(mu)
weights={'p0+':(1,0,0,0,0),'p0-':(-1,0,0,0,0),'p1+':(0,1,0,0,0),'p1-':(0,-1,0,0,0),'p2+':(0,0,1,0,0),'p3+':(0,0,0,1,0),'p4+':(0,0,0,0,1),'high+':(0,0,1,1,1),'p0p1-':(-1,-1,0,0,0)}
for n,w in weights.items():print(n,screen(w,MU))
# warm finite-T bound approx from simple local entropy before final directed exact.
print('thermal screening')
for T in [.025,.05,.075,.1,.125,.15,.175,.2,.225,.25,.3]:
 def m(b):
  z=sum(d*np.exp(-b*s*(s+1)) for s,d in enumerate([3,18,30,21,9]))
  return (float(MU)+T*np.log(z))/(1-T*b)
 o=minimize_scalar(m,bounds=(0,min(4,.99/T)),method='bounded')
 b=round(o.x,3);mu=m(b)
 print(T,b,mu,screen(weights['p1-'],F(str(mu))))
