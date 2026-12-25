import sys,itertools,numpy as np
from collections import defaultdict
from exact_transfer import F,dense,charge_sparse
rng=np.random.default_rng(8213)
phys=[-1,0,0,1];d=len(phys);N=3
def make(q):
 out=[]
 for a,b in zip(q,q[1:]):
  X=np.zeros((len(a),d,len(b)),dtype=object)
  for i,j,k in itertools.product(range(len(a)),range(d),range(len(b))):
   if a[i]+phys[j]==b[k]:X[i,j,k]=int(rng.integers(-2,3))
  out.append(X)
 return out
def amplitude(T,I):
 E=np.array([[1]],dtype=object)
 for k,i in enumerate(I):E=E@T[k][:,i,:]
 return int(E[0,0])
def brute(A,B,mpo,G):
 words=list(itertools.product(range(d),repeat=N));AV={i:amplitude(A,i)for i in words};BV={i:amplitude(B,i)for i in words};n=h=0
 for i,j in itertools.product(words,repeat=2):
  c=AV[i]*BV[j]
  if not c:continue
  n+=c*int(np.prod([int(G[i[k],j[k]])for k in range(N)],dtype=object));E=[1]
  for k,(dl,dr,W)in enumerate(mpo):
   z=[0]*dr
   for l,r,O in W:z[r]+=E[l]*int(O[i[k],j[k]])
   E=z
  h+=c*E[0]
 return n,h
for case in range(20):
 qa=[[0],[-1,0,0,1],[-2,-1,0,1,2],[0]]
 qb=[[0],[-1,-1,0,1,1],[-1,0,0,0,1],[0]]
 A=make(qa);B=make(qb)
 G=F(rng.integers(-2,3,size=(d,d)).astype(object))
 W=[]
 for dl,dr in [(1,2),(2,3),(3,1)]:
  terms=[]
  for l,r in itertools.product(range(dl),range(dr)):
   O=F(rng.integers(-2,3,size=(d,d)).astype(object))
   terms.append((l,r,O))
   if (case+l+r)%3==0:terms.append((l,r,O)) # repeated identical object transition to same output accumulates exactly
   if (case+l+r)%5==0:terms.append((l,r,-O))
  W.append((dl,dr,terms))
 want=brute(A,B,W,G);assert dense(A,B,qa,qb,phys,W,G)==charge_sparse(A,B,qa,qb,phys,W,G)==want
 # Explicit global charge reversal for B (same tensor coeffs with physical indices remapped).
 if case<5:
  V=[b[:,[3,1,2,0],:]for b in B];qneg=[[-x for x in v]for v in qb]
  want=brute(A,V,W,G);assert dense(A,V,qa,qneg,phys,W,G)==charge_sparse(A,V,qa,qneg,phys,W,G)==want
print('INDEPENDENT arbitrary mixed-charge operator tests PASS 20+5 reversed-charge')
# cancellation and empty transition set, no reference to positivity.
A=make(qa);B=make(qb);W=[(1,1,[])for k in range(N)]
assert dense(A,B,qa,qb,phys,W,G)==charge_sparse(A,B,qa,qb,phys,W,G)==brute(A,B,W,G)
print('INDEPENDENT empty MPO channel cancellation PASS')
# Negative mismatched exact charge mask.
B[0][0,0,2]=1
try:charge_sparse(A,B,qa,qb,phys,W,G)
except AssertionError:print('INDEPENDENT invalid charge mask rejected')
else:raise AssertionError('mask accepted')
