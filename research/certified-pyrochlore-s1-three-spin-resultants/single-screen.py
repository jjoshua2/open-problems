from itertools import product,combinations
from math import comb,prod
import numpy as np
from scipy.linalg import eigvalsh,eigh
from scipy.optimize import minimize_scalar
from fractions import Fraction as F
U=F('-1.462948907');MU=4*(U+2)
js=(1,1,1,1);B=[ks for ks in product(range(3),repeat=4)if sum(ks)==4];n=len(B);idx={k:i for i,k in enumerate(B)}
G=np.array([prod(comb(2,k)for k in ks)for ks in B]);I=np.eye(n,dtype=np.int64)
def cas(ind):
 C=np.zeros((n,n),dtype=np.int64)
 for i,ks in enumerate(B):
  d=2*len(ind)
  for p,q in combinations(ind,2):
   d+=2*(ks[p]-1)*(ks[q]-1)
   for r,s in [(p,q),(q,p)]:
    if ks[r]<2 and ks[s]>0:
     k=list(ks);k[r]+=1;k[s]-=1;C[idx[tuple(k)],i]=(ks[r]+1)*(3-ks[s])
  C[i,i]=d
 return C
def proj(C,j,maxj):
 A=I.astype(float)
 for k in range(maxj+1):
  if j!=k:A=A@(C-k*(k+1)*I)/(j*(j+1)-k*(k+1))
 return A
C=cas(range(4));P=[sum(proj(cas(ind),j,3)for ind in combinations(range(4),3))/4 for j in range(4)]
g=np.sqrt(G.astype(float));C=C*g[:,None]/g[None,:];P=[v*g[:,None]/g[None,:]for v in P]
for j,v in enumerate(P):
 assert np.max(abs(v-v.T))<1e-10
 print('q',j,'range',eigvalsh(v)[[0,-1]])
 for sg in [-1,1]:
  def cost(l):return eigvalsh(sg*v-l*C)[-1]+l*float(MU)
  o=minimize_scalar(cost,bounds=(0,1),method='bounded',options={'xatol':1e-11})
  print('sign',sg,'lam',o.x,'c',cost(o.x)-o.x*float(MU),'bound',cost(o.x),'zero',cost(0))
 vals,V=eigh(v);K=V[:,abs(vals)<1e-9]
 if K.shape[1]:print('kernel Cmin',eigvalsh(K.T@C@K)[0])
