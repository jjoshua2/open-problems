import numpy as np
from math import comb,sqrt
from itertools import product,combinations_with_replacement,combinations
from scipy.linalg import eigh,eigvalsh
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix,eye,csr_matrix
from scipy.sparse.linalg import eigsh
blocks={}
from fractions import Fraction as F
import sympy as sp
import json
results=[]
# Frozen exact integer kernel and shift proposals from separate numerical screen.
WIT={tuple(a):(q,s) for a,q,s in [[[0,0,0],[-2,-2,-2,3,-2,-2,-2],1079],[[0,0,1],None,214],[[0,0,2],[0,3,6,-3,1,6,-2,3,0,0,-2,-3,3,-3,-2,0,0,3,-2,6,1,-3,6,3,0],1400],[[0,1,1],None,79],[[0,1,2],None,165],[[0,2,2],None,1043],[[1,1,1],[0,-2,1,1,0,1,1,0,-2,0,1,1,-2,1,0,0,-2,0,1,0,-1,-1,0,0,3,-1,0,-2,1,0,1,0,-1,0,3,0,-1,-1,0,0,1,0,-2,1,0,1,-2,1,1,0,0,1,0,-2,-1,0,0,0,-1,-1,3,-2,0,0,1,0,1,0,0,0,0,0,0,0,1,0,1,0,0,-2,3,-1,-1,0,0,0,-1,-2,0,1,0,0,1,1,-2,1,0,1,-2,0,1,0,0,-1,-1,0,3,0,-1,0,1,0,1,-2,0,-1,3,0,0,-1,-1,0,1,0,-2,0,0,1,-2,1,1,0,-2,0,1,1,0,1,1,-2,0],789],[[1,1,2],None,529],[[1,2,2],None,675],[[2,2,2],None,2421]]}
def maxrows(A):return max(map(int,np.asarray(abs(A).sum(axis=1)).ravel()))
def safeprod(A,B):
 assert maxrows(A)*maxrows(B)<2**62
 return A@B
def symdiag(A):
 return np.asarray(A.toarray(),dtype=np.int64)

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
  cg=G[:,None]*Ct.toarray();assert np.array_equal(cg,cg.T)
  # P1 = - C(C-6)(C-12)(C-20)/1440
  P=safeprod(safeprod(safeprod(Ct,Ct-6*I),Ct-12*I),Ct-20*I)
  pg=G[:,None]*P.toarray();assert np.array_equal(pg,pg.T)
  assert (safeprod(P,P)+1440*P).nnz==0
  # all local eigenvalues necessarily s(s+1), check polynomial annihilator too.
  Q=safeprod(P,Ct-2*I);assert Q.nnz==0
  assert maxrows(A)+maxrows(P)<2**61
  A-=P;Csum+=Ct

 # Exact Q=A*G with P1sum numerator /1440. A+360 Csum-2880 I >=0.
 Q=symdiag(A+360*Csum-2880*I)
 assert int(max(abs(Q).ravel()))*int(max(G))<2**60
 Q=G[:,None]*Q
 assert np.array_equal(Q,Q.T)
 # Kernel correction where exact singular. Numerical kernel is only a proposal.
 kvec,shift=WIT[abc];null=kvec is not None
 if null:
  assert any(kvec)
  assert all(sum(int(Q[i,j])*kvec[j] for j in range(n))==0 for i in range(n)),(abc,'kernel reconstruction')
  assert max(abs(x) for x in kvec)**2*1440+int(max(abs(Q).ravel()))<2**60
  q=np.array(kvec,dtype=np.int64)
  # exact rank-one correction, nullspace Qq=0 verified above. A+1440 qq^T PSD => A PSD.
  Q=Q+1440*np.outer(q,q)
 assert shift>=1
 D=2**12
 # untrusted floating factor proposal only; exact diagonally dominant residual below.
 L=np.rint(np.linalg.cholesky(Q.astype(float)-shift*np.eye(n))*D)
 assert np.all(np.isfinite(L)) and np.max(np.abs(L))<2**30
 L=L.astype(np.int64)
 maxsq=max(sum(int(z)**2 for z in row) for row in L)
 assert maxsq<2**60
 assert int(max(abs(Q).ravel()))*D**2+maxsq<2**62
 R=Q*D**2-L@L.T
 # Python ints for all absolute residual row sums, no reduction overflow.
 margin=min(int(R[i,i])-sum(abs(int(R[i,j]))for j in range(n)if j!=i)for i in range(n))
 assert margin>0,(abc,margin,shift)
 results.append(dict(abc=abc,n=n,kernel=kvec,shift=shift,D=D,maxsq=maxsq,margin=margin))
 print(abc,n,'kernel',null,'shift',shift,'strict residual margin',margin,flush=True)
# Reduced dimensions with all ordered outer-pair assignments equal full 9-spin Mz0 census.
from math import factorial
from collections import Counter
assert sum(r['n']*factorial(3)//np.prod([factorial(m)for m in Counter(r['abc']).values()]) for r in results)==sum(1 for t in product(range(3),repeat=9)if sum(t)==9)
print('All-sector physical Mz0 census PASS')
print('RESULT',json.dumps(results,separators=(',',':')))
print('ALL TEN TRIANGLE SECTORS EXACT PSD PASS')
