from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as F
from math import comb,prod
import numpy as np
from scipy.linalg import eigh,eigvalsh
from scipy.optimize import minimize_scalar
U=F('-0.493540241');MU=4*(U+F(3,4))
blocks={}
for abc in combinations_with_replacement(range(2),3):
 js=(1,1,1)+tuple(2*a for a in abc) # twice spin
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
   assert d.denominator==1
   C[i,i]=int(d)
  return C
 I=np.eye(n,dtype=np.int64);Csum=np.zeros((n,n),dtype=np.int64);Psum=np.zeros((3,n,n),dtype=np.int64)
 for i in range(3):
  C=cas([i,(i+1)%3,3+i])
  assert np.array_equal(G[:,None]*C,(G[:,None]*C).T)
  P=[2*(C-2*I)@(C-6*I),3*C@(6*I-C),C@(C-2*I)]
  assert np.array_equal(sum(P),24*I)
  for v in P:assert np.array_equal(v@v,24*v)
  Csum+=C;Psum+=P
 g=np.sqrt(G.astype(float));Q=Csum*g[:,None]/g[None,:];Ps=Psum*g[None,:,None]/g[None,None,:]/24.
 assert np.max(abs(Q-Q.T))<1e-10
 blocks[abc]=(Q,Ps)
 print(abc,n,'Cmin',eigvalsh(Q)[0])
 for s,W in enumerate(Ps):
  vals,v=eigh(W);ker=v[:,abs(vals)<1e-8]
  print('  p',s,'max',vals[-1]/3,'min',vals[0]/3,'kernel',ker.shape[1],'Cmin in kernel',eigvalsh(ker.T@Q@ker)[0] if ker.shape[1] else None)
def screen(w,mu):
 def cost(l):
  return max((eigvalsh(np.einsum('i,ijk->jk',w,P)-l*C)[-1],k)for k,(C,P)in blocks.items())[0]/3+l*float(mu)
 oo=minimize_scalar(cost,bounds=(-1,1),method='bounded',options={'xatol':1e-10})
 return oo.x,2*0+3*(cost(oo.x)-oo.x*float(mu)),cost(oo.x),cost(0.)
for s in range(3):
 for d in (-1,1):
  w=[0]*3;w[s]=d
  print('w',w,'bound',screen(w,MU))
# local energy dependence for nonzero class
for mu in [1.0,1.025839036,1.2,1.5,1.75,2.0,2.5,3.0]:
 print('mu',mu,'p0 lower',screen([-1,0,0],mu),'p1 lower',screen([0,-1,0],mu),'p2 lower',screen([0,0,-1],mu))
