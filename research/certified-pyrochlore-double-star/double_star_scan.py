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
# 2 core tets share spin 0; outer triplets join six other core spins.
N=13; A=build(N,list(combinations(range(4),2))+list(combinations([0,4,5,6],2)))
B=build(N,[(i,i+6) for i in range(1,7)])
for w in np.linspace(1,6,51):
 e=eigsh(w*A+B,k=1,which='SA',tol=1e-10,return_eigenvectors=False)[0]/4-6*.75
 print(f'{w:.4f} {e/(2*(2*w+6)):.12f} {e:.12f}',flush=True)
