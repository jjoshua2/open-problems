import itertools,numpy as np
from scipy.linalg import eigh
def local(Lx,Ly,h,T):
 n=Lx*Ly;d=1<<n;pts=list(itertools.product(range(Lx),range(Ly)));E=[(i,j)for i,p in enumerate(pts)for j,q in enumerate(pts)if i<j and abs(p[0]-q[0])+abs(p[1]-q[1])==1]
 z=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)],float)
 H=np.diag(-sum(z[:,i]*z[:,j]for i,j in E))
 for t in range(d):
  for i in range(n):H[t,t^(1<<i)]=-h
 e,U=eigh(H);p=np.exp(-(e-e[0])/T);p/=p.sum()
 de=e[None,:]-e[:,None];dp=p[:,None]-p[None,:]
 beta=1/T
 with np.errstate(invalid='ignore',divide='ignore'):W=np.where(np.abs(de)<1e-9,beta*p[:,None],dp/de)
 V=np.array([U.T@(z[:,i,None]*U)for i in range(n)])
 C=np.einsum('iab,jab,ab->ij',V,V,W,optimize=True)
 # best each displacement, permits full lattice translation invariance.
 vals={}
 for i,p0 in enumerate(pts):
  for j,q in enumerate(pts):
   k=tuple(abs(p0[a]-q[a])for a in range(2));k=tuple(sorted(k));vals[k]=max(vals.get(k,0),C[i,j])
 full=0
 for dx,dy in itertools.product(range(-(max(Lx,Ly)-1),max(Lx,Ly)),repeat=2):
  k=tuple(sorted((abs(dx),abs(dy))))
  if k in vals:full+=vals[k]
 return np.sum(C)/n,full,vals
for h in [1,2,3.05,3.5,4]:
 for T in [.25,.5,1,2]:
  a,b,c=local(2,3,h,T)
  print(h,T,a,b,c,flush=True)
