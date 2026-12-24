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

# Certify H_cluster >= -15.5325, exactly -6213/400.
# H_phys=(37*A+10*B-180*I)/40. A and B have integer Pauli entries.
# Multiply shifted matrix by 1000 to work in integers.
M=(1000*(37*A+10*B)).toarray(); M[np.diag_indices_from(M)] += 621300-180000
assert np.array_equal(M,M.T)
# Propose cholesky only. Every subsequent check uses integer identities.
S=2**15;R=np.rint(np.linalg.cholesky(M.astype(np.float64)-np.eye(len(M))*18)*S).astype(np.int64)
# Integer product exactly in binary64 by Cauchy-Schwarz: all partial sums
# of signed products bounded in absolute value by max row sum of squares <2^53.
# All input entries integer exactly representable. Each multiplication and sum exact.
row_norm_max=max(sum(int(x)**2 for x in row) for row in R)
assert row_norm_max<2**53
Q=(R.astype(np.float64)@R.T.astype(np.float64)).astype(np.int64)
assert np.max(np.abs(M)) < (2**63-1-row_norm_max)//(S*S)
D=M*S*S-Q
assert np.array_equal(D,D.T)
assert int(np.max(np.abs(D)))*len(D)<2**63
marg=np.diag(D)-(np.sum(np.abs(D),axis=1)-np.abs(np.diag(D)))
print('dim',len(M),'max row squared',row_norm_max,'denominator squared',S*S,'minDD',min(marg))
assert min(marg)>0
np.save('double_star_R.npy',R,allow_pickle=False)
print('certificate PASS: Ecluster>=-15.5325 and E/site>= -6213/10720 =',-6213/10720)
