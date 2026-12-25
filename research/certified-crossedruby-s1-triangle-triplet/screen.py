import numpy as np
from math import comb,sqrt
from itertools import product,combinations_with_replacement,combinations
from scipy.linalg import eigh,eigvalsh
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix,eye,csr_matrix
from scipy.sparse.linalg import eigsh
blocks={}
for abc in combinations_with_replacement(range(3),3):
 js=(1,1,1)+abc
 B=[k for k in product(*(range(2*j+1)for j in js))if sum(k)==sum(js)]
 n=len(B);idx={k:i for i,k in enumerate(B)};G=np.array([np.prod([comb(2*j,k)for j,k in zip(js,ks)])for ks in B],dtype=np.int64)
 def C(inds):
  rows=[];cols=[];vs=[]
  for i,ks in enumerate(B):
   diag=sum(js[p]*(js[p]+1) for p in inds)
   for p,q in combinations(inds,2):
    diag+=2*(ks[p]-js[p])*(ks[q]-js[q])
    for r,s in ((p,q),(q,p)):
     if ks[r]<2*js[r] and ks[s]>0:
      k=list(ks);k[r]+=1;k[s]-=1
      rows.append(idx[tuple(k)]);cols.append(i);vs.append((ks[r]+1)*(2*js[s]-ks[s]+1))
   rows.append(i);cols.append(i);vs.append(diag)
  return coo_matrix((np.array(vs,dtype=np.int64),(rows,cols)),shape=(n,n)).tocsr()
 A=csr_matrix((n,n),dtype=np.int64);Csum=A.copy()
 I=eye(n,dtype=np.int64,format='csr')
 for i in range(3):
  Ct=C([i,(i+1)%3,3+i])
  # P1 = - C(C-6)(C-12)(C-20)/1440
  P=Ct@(Ct-6*I)@(Ct-12*I)@(Ct-20*I)
  A-=P;Csum+=Ct
 g=np.sqrt(G.astype(float))
 W=A.toarray()*g[:,None]/g[None,:]/1440.
 H=Csum.toarray()*g[:,None]/g[None,:]
 assert np.max(abs(W-W.T))<1e-10 and np.max(abs(H-H.T))<1e-10
 blocks[abc]=(W,H)
 vals,vecs=eigh(W);ker=vecs[:,abs(vals)<1e-8]
 k=ker.shape[1]
 if k:lo=eigvalsh(ker.T@H@ker,subset_by_index=[0,0])[0]
 else:lo=np.inf
 print(abc,n,'kernel',k,'Cmin',lo,flush=True)
MU=4*(2-1.490152064)
def cost(lam):
 vals=[(eigvalsh(-W-lam*H,subset_by_index=[len(H)-1,len(H)-1])[0],abc) for abc,(W,H) in blocks.items()]
 c,ik=max(vals);return c/3+lam*MU,c,ik
for l in [0,.01,.02,.04,.06,.08,.1,.12,.15,.2,.3]:
 print('lambda',l,'cost',cost(l),flush=True)
o=minimize_scalar(lambda x:cost(x)[0],bounds=(0,.4),method='bounded',options=dict(xatol=1e-8))
print('BEST',o.x,cost(o.x))
