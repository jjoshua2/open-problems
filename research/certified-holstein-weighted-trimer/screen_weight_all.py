import numpy as np,itertools,math
from scipy.sparse import coo_matrix,kron,eye,diags
from scipy.sparse.linalg import eigsh
def block(L,a,M=12,Nup=0,Ndn=0,weights=None):
 if weights is None:weights=[1/3]*L
 if Nup+Ndn==0:return 0
 st=[(u,d)for u in range(1<<L)for d in range(1<<L)if u.bit_count()==Nup and d.bit_count()==Ndn];idx={x:i for i,x in enumerate(st)};d=len(st);p=M+1;P=p**L
 H=np.zeros((d,d));occ=[]
 for k,(u,v)in enumerate(st):
  occ.append([((u>>i)&1)+((v>>i)&1)for i in range(L)])
  for j in range(L-1):
   b=3<<j
   if (u&b).bit_count()==1:H[k,idx[(u^b,v)]]=-a/2
   if (v&b).bit_count()==1:H[k,idx[(u,v^b)]]=-a/2
 def op(i,B):
  A=eye(1,format='csr')
  for j in range(L):A=kron(A,B if i==j else eye(p,format='csr'),format='csr')
  return A
 A=kron(coo_matrix(H),eye(P),format='csr')+kron(eye(d),diags([sum(x*y for x,y in zip(np.unravel_index(k,(p,)*L),weights)) for k in range(P)]),format='csr')
 B=diags([np.sqrt(np.arange(1,p))]*2,[-1,1],shape=(p,p),format='csr')
 for i in range(L):A-=weights[i]*kron(diags(np.array(occ)[:,i]),op(i,B),format='csr')
 if A.nnz==0:return 0
 return eigsh(A,k=1,which='SA',tol=1e-8,v0=np.ones(A.shape[0]),return_eigenvectors=False)[0]


for mid in [.19,.2,.21,.22,.23,.24,.25]:
 W=[(1-mid)/2,mid,(1-mid)/2]
 vals=[]
 for L,ww in [(1,W[:1]),(2,W[:2]),(3,W)]:
  for u in range(min(2,L)+1):
   for d in range(min(2,L)+1):
    if u+d==0:continue
    e=block(L,1,12,u,d,ww)
    vals.append((e/(u+d),L,u,d,e))
 print(mid,'min',min(vals),'all',vals,flush=True)
