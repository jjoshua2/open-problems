import numpy as np
from itertools import combinations
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from math import comb

def build(N,bonds):
 basis=[sum(1<<j for j in s) for s in combinations(range(N),N//2)];ix={s:i for i,s in enumerate(basis)}
 rows=[];cols=[];data=[]
 for c,s in enumerate(basis):
  diag=0
  for i,j in bonds:
   diff=((s>>i)^(s>>j))&1
   diag+=1-2*diff
   if diff: rows.append(ix[s^(1<<i)^(1<<j)]);cols.append(c);data.append(2)
  rows.append(c);cols.append(c);data.append(diag)
 return coo_matrix((data,(rows,cols)),shape=(len(basis),len(basis)),dtype=np.int64).tocsr()

N=13; A=build(N,[(0,i) for i in range(1,7)]); B=build(N,list(combinations(range(1,4),2))+list(combinations(range(4,7),2))); C=build(N,[(i,i+6) for i in range(1,7)])
for mode,a,b,L in [('narrow',1072,1022,17132),('wide',8790,3399,62220)]:
 M=(a*A+b*B+300*C).toarray();M[np.diag_indices_from(M)]+=L-4500
 S=2**18
 R=np.rint(np.linalg.cholesky(M.astype(float)-np.eye(len(M))*2)*S).astype(np.int64)
 np.save('aniso_'+mode+'_R.npy',R,allow_pickle=False)
 print(mode,'generated',R.shape)
