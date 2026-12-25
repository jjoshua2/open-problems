from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as F
from math import comb,prod
import numpy as np
from scipy.linalg import eigh,eigvalsh
from scipy.optimize import minimize_scalar
U=F('-0.493540241');MU=4*(U+F(3,4))
blocks={}

for a,b in combinations_with_replacement(range(3),2):
 js=(1,2*a+1,2*b+1) # outer triples spin 1/2 or 3/2. use a,b only0,1
 if max(a,b)>1:continue
 B=[k for k in product(*(range(j+1)for j in js))if 2*sum(k)==sum(js)+1]
 n=len(B);idx={k:i for i,k in enumerate(B)};G=np.array([prod(comb(j,k)for j,k in zip(js,ks))for ks in B])
 def cas(ind):
  C=np.zeros((n,n),dtype=np.int64)
  for i,ks in enumerate(B):
   d=sum(F(js[p]*(js[p]+2),4)for p in ind)
   for p,q in combinations(ind,2):
    d+=F((2*ks[p]-js[p])*(2*ks[q]-js[q]),2)
    for r,s in ((p,q),(q,p)):
     if ks[r]<js[r] and ks[s]>0:
      z=list(ks);z[r]+=1;z[s]-=1
      C[idx[tuple(z)],i]=(ks[r]+1)*(js[s]-ks[s]+1)
   assert d.denominator==1;C[i,i]=int(d)
  return C
 I=np.eye(n,dtype=np.int64);Csum=np.zeros((n,n),dtype=np.int64);Psum=np.zeros((3,n,n),dtype=np.int64)
 for i in [1,2]:
  C=cas([0,i])
  P=[2*(C-2*I)@(C-6*I),3*C@(6*I-C),C@(C-2*I)]
  assert np.array_equal(sum(P),24*I)
  Csum+=C;Psum+=P
 g=np.sqrt(G.astype(float));Q=Csum*g[:,None]/g[None,:];Ps=Psum*g[None,:,None]/g[None,None,:]/24.
 blocks[a,b]=(Q,Ps)
def screen(w):
 def cost(l):
  return max(eigvalsh(np.einsum('i,ijk->jk',w,P)-l*C)[-1]for C,P in blocks.values())/2+l*float(MU)
 oo=minimize_scalar(cost,bounds=(0,1),method='bounded')
 return oo.x,cost(oo.x)
for w in [[0,-1,0],[0,0,1],[-1,0,0]]:
 print('pair',w,screen(w))
