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
  Csum=csr_matrix((n,n),dtype=np.int64);Psum=Csum.copy()
  for inds in [(0,3),(0,1,2),(1,4)]:
   C=cas(inds);P=C@(C-6*I)@(C-12*I)@(C-20*I);Psum-=P;Csum+=C
  g=np.sqrt(G.astype(float));Cs=Csum.toarray()*g[:,None]/g[None,:];Ps=Psum.toarray()*g[:,None]/g[None,:]/1440.
  assert np.max(abs(Cs-Cs.T))<1e-10 and np.max(abs(Ps-Ps.T))<1e-10
  blocks[(a,b,c)]=(Cs,Ps)
  print(a,b,c,n,flush=True)
def obj(l):
 values=[(eigvalsh(P+l*C,subset_by_index=[0,0])[0],k)for k,(C,P)in blocks.items()]
 m,k=min(values);return m/3-l*float(MU),m,k
for l in [0,.01,.05,.0785,.087719,.1,.12,.15,.2,.25]:
 print('lambda',l,obj(l),flush=True)
o=minimize_scalar(lambda x:-obj(x)[0],bounds=(0,.3),method='bounded',options=dict(xatol=1e-7))
print('BEST',o.x,obj(o.x),flush=True)
# no-triplet local kernel Csum floor
v=[]
for k,(C,P)in blocks.items():
 w,V=eigh(P);Q=V[:,abs(w)<1e-8]
 if Q.shape[1]:
  m=eigvalsh(Q.T@C@Q,subset_by_index=[0,0])[0]
  v.append((m,k,Q.shape[1]));print('KERNEL',k,Q.shape[1],m,flush=True)
print('KERNEL MIN',min(v),flush=True)
