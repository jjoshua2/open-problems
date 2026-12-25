from itertools import product
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
def matrix(sp,E,const):
 ss=[t for t in product(*(range(-s,s+1) for s in sp)) if sum(t)==0];ix={t:i for i,t in enumerate(ss)};r=[];c=[];v=[]
 for i,m in enumerate(ss):
  diag=const
  for a,b,w in E:
   diag+=w*m[a]*m[b]
   for d in (-1,1):
    z=list(m);z[a]+=d;z[b]-=d
    if abs(z[a])<=sp[a] and abs(z[b])<=sp[b]:
     x=np.sqrt((sp[a]*(sp[a]+1)-m[a]*(m[a]+d))*(sp[b]*(sp[b]+1)-m[b]*(m[b]-d)))
     r.append(ix[tuple(z)]);c.append(i);v.append(w*x/2)
  r.append(i);c.append(i);v.append(diag)
 return coo_matrix((v,(r,c)),shape=(len(ss),len(ss))).tocsr()
def min_e(H):return np.linalg.eigvalsh(H.toarray())[0] if H.shape[0]<=4 else eigsh(H,k=1,which='SA',return_eigenvectors=False,tol=1e-10)[0]
from itertools import combinations_with_replacement,combinations
for k in (3,):
 out=[]
 for abc in combinations_with_replacement(range(4),k):
  sp=[1]*4+list(abc);E=[]
  for i,j in combinations(range(4),2):
   E.append((i,j,2*k+2*((i<k)+(j<k))))
  for i,a in enumerate(abc):E.append((i,4+i,4))
  const=sum(a*(a+1)-6 for a in abc)
  H=matrix(sp,E,const);e=min_e(H)/(12*k);out.append((e,abc,H.shape[0]))
  print(e,abc,H.shape[0],flush=True)
 print('min',sorted(out)[:5])
