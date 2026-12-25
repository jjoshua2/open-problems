from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
from math import comb
import numpy as np
# Independently reconstruct squared star spectrum by exact characteristic moments (no eigensolver).
# Every m active outer even-parity sites gives hard-core hopping on m+1 bits.
FULL=Counter({0:2*4**6})
for m in range(7):
 n=m+1;cnt=Counter({0:0})
 for j in range(m//2+1):
  d=m-2*j;multip=comb(m,j)-(comb(m,j-1)if j else 0)
  cnt[0]+=2*multip
  for l in range(d):cnt[(l+1)*(d-l)]+=2*multip
 assert sum(cnt.values())==2**n
 moments=[0]*(2**n+1)
 for occ in range(n+1):
  basis=[s for s in range(2**n)if s.bit_count()==occ];d=len(basis);idx={s:i for i,s in enumerate(basis)}
  H=np.zeros((d,d),dtype=object)
  for k,s in enumerate(basis):
   for j in range(1,n):
    if (s&1)!=((s>>j)&1):H[idx[s^1^(1<<j)],k]+=1
  assert np.array_equal(H,H.T)
  diag=np.eye(d,dtype=object);H2=H@H
  for p in range(len(moments)):
   moments[p]+=int(np.trace(diag))
   if p+1<len(moments):diag=diag@H2
 assert moments==[sum(v*z**p for z,v in cnt.items())for p in range(len(moments))]
 for z,v in cnt.items():FULL[z]+=v*comb(6,m)*2**(6-m)
 print('STAR m',m,'exact full squared moments',len(moments),flush=True)
assert FULL=={0:11624,2:1716,1:1144,3:832,4:676,6:264,5:48,8:48,9:24,10:4,12:4}
print('STAR full Fock exact squared spectrum',FULL,flush=True)
# Cubic stars incidence and dimer tiling in compatible even tori. Explicit undirected counts.
for L in (4,6,8):
 pts=list(product(range(L),repeat=3));E=set();H1={};S=Counter();B=Counter();D=Counter()
 def v(x,j,t):
  y=list(x);y[j]=(y[j]+t)%L;return tuple(y)
 for x in pts:
  ns={v(x,j,t)for j in range(3)for t in(-1,1)};assert len(ns)==6
  S.update({x}|ns);B.update(tuple(sorted((x,y)))for y in ns)
  for j in range(3):
   y=v(x,j,1);e=tuple(sorted((x,y)));assert e not in E;E.add(e)
   # hopping coefficient i (-1)^(prior coords) times antiperiodic seam sign. H1 is h/i real antisymmetric.
   z=(-1)**sum(x[:j]) * (-1 if x[j]==L-1 else 1)
   H1[x,y]=z;H1[y,x]=-z
  if x[0]%2==0:D.update([tuple(sorted((x,v(x,0,1))))])
 assert set(S.values())=={7}and set(B.values())=={2}and set(B)==E
 assert len(E)==3*len(pts)and len(H1)==6*len(pts) and sum(c*c for c in H1.values())==6*len(pts)
 assert set(D.values())=={1}and len(D)==len(pts)//2 and set(D)<=E and set(Counter(p for e in D for p in e).values())=={1}
 print('CUBIC geometry',L,'7-site 7-cover, bond2, 6N hopping Hilbert-Schmidt, N/2 dimers',flush=True)
# Exact even parity dimer energy and correlation using symbolic Pauli X and real antisymmetric iY.
X=np.array([[0,1],[1,0]],object);iY=np.array([[0,1],[-1,0]],object);u=np.array([1,1],object);v=np.array([1,-1],object)
A=np.kron(u,v);B=np.kron(v,u)
# basis vectors have norm²4, orthogonal; all 2x2 projected moments rational with factor1/4.
J=np.column_stack((A,B))
def proj(O):return (J.T@O@J)
assert np.array_equal(proj(np.eye(4,dtype=object)),4*np.eye(2,dtype=object))
assert np.array_equal(proj(np.kron(X,X)),-4*np.eye(2,dtype=object))
assert np.array_equal(proj(-np.kron(iY,iY)),4*X)
assert np.array_equal(proj(np.kron(X,np.eye(2,dtype=object))),np.diag([4,-4]))
assert np.array_equal(proj(np.kron(np.eye(2,dtype=object),X)),np.diag([-4,4]))
assert np.count_nonzero(proj(np.kron(iY,np.eye(2,dtype=object))))==0
ab=F(1,20);E=-F(1,4)-ab/2-F(5,4)*(1-4*ab*ab)
assert E==-F(3,2)-F(1,80)
print('DIMER exact Rayleigh upper',E,flush=True)
