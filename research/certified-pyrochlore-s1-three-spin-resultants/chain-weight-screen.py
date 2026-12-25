from itertools import product,combinations,combinations_with_replacement
from math import comb,prod
from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,eye
from scipy.linalg import eigh,eigvalsh
from scipy.optimize import minimize_scalar
from time import monotonic
U=F('-1.462948907');MU=4*(U+2)
blocks={}
for a in range(3):
 for b,c in combinations_with_replacement(range(4),2):
  js=(1,1,a,b,c)
  B=[ks for ks in product(*(range(2*j+1)for j in js))if sum(ks)==sum(js)]
  n=len(B);idx={k:i for i,k in enumerate(B)}
  G=np.array([prod(comb(2*j,k)for j,k in zip(js,ks))for ks in B],dtype=np.int64)
  I=eye(n,dtype=np.int64,format='csr')
  def cas(inds):
   rows=[];cols=[];v=[]
   for i,ks in enumerate(B):
    diag=sum(js[p]*(js[p]+1)for p in inds)
    for p,q in combinations(inds,2):
     diag+=2*(ks[p]-js[p])*(ks[q]-js[q])
     for r,s in ((p,q),(q,p)):
      if ks[r]<2*js[r] and ks[s]>0:
       k=list(ks);k[r]+=1;k[s]-=1
       rows.append(idx[tuple(k)]);cols.append(i);v.append((ks[r]+1)*(2*js[s]-ks[s]+1))
    rows.append(i);cols.append(i);v.append(diag)
   return coo_matrix((np.array(v,dtype=np.int64),(rows,cols)),shape=(n,n)).tocsr()
  Csum=csr_matrix((n,n),dtype=np.int64);Psum=Csum.copy();ca=[];pa=[]
  for inds in [(0,3),(0,1,2),(1,4)]:
   C=cas(inds);P=C@(C-6*I)@(C-12*I)@(C-20*I);Psum-=P;Csum+=C;ca.append(C);pa.append(-P)
  g=np.sqrt(G.astype(float));Cs=Csum.toarray()*g[:,None]/g[None,:];Ps=Psum.toarray()*g[:,None]/g[None,:]/1440.
  assert np.max(abs(Cs-Cs.T))<1e-10 and np.max(abs(Ps-Ps.T))<1e-10
  blocks[(a,b,c)]=(Cs,Ps,*[M.toarray()*g[:,None]/g[None,:] for M in [ca[1],ca[0]+ca[2]]],*[M.toarray()*g[:,None]/g[None,:]/1440. for M in [pa[1],pa[0]+pa[2]]])
  print(a,b,c,n,flush=True)

from scipy.optimize import minimize
# x=(central proj weight; central and outer Casimir coefficients). End weights=(3-w)/2.
# Convex combination of every translated role gives average p1 and λμ.
def cost(x,verbose=False):
 w,lc,le=x;we=(3-w)/2
 v=[(eigvalsh(w*Pc+we*Pe+lc*Cc+le*Ce,subset_by_index=[0,0])[0],k)for k,(C,P,Cc,Ce,Pc,Pe) in blocks.items()]
 m,k=min(v);v=m/3-(lc+2*le)*float(MU)/3
 return (v,m,k)if verbose else -v
starts=[(1.5,.087719*1.5,.087719*.75),(1.5,.0785*1.5,.0785*.75),(1,.03,.03),(2,.15,.03),(.5,.05,.1)]
for x in starts:
 print('START',x,cost(x,True),flush=True)
 r=minimize(cost,x,method='Nelder-Mead',options={'maxiter':350,'xatol':1e-8,'fatol':1e-10})
 print('OPT',r.x,cost(r.x,True),r.nfev,flush=True)
