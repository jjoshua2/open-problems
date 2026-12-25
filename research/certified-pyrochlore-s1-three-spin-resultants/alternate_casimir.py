from itertools import product,combinations
from math import comb,prod,lcm
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.sparse import coo_matrix,csr_matrix,eye
from scipy.linalg import eigvalsh,eigh,qr
from flint import fmpz_mat
from time import monotonic
import json
# Full 7 physical spin1 in global Mz0, every SU2 scalar total-spin multiplet represented.
B=[k for k in product(range(3),repeat=7)if sum(k)==7];n=len(B);idx={k:i for i,k in enumerate(B)}
assert n==sum(1 for t in product((-1,0,1),repeat=7)if sum(t)==0)==393
G=np.array([prod(comb(2,k)for k in ks)for ks in B],dtype=np.int64)
I=eye(n,dtype=np.int64,format='csr')
def maxrows(A):return max(map(int,np.asarray(abs(A).sum(axis=1)).ravel()))
def mul(A,B):
 assert maxrows(A)*maxrows(B)<2**62
 return A@B
def cas(inds):
 rows=[];cols=[];v=[]
 for i,ks in enumerate(B):
  diag=2*len(inds)
  for p,q in combinations(inds,2):
   diag+=2*(ks[p]-1)*(ks[q]-1)
   for r,s in ((p,q),(q,p)):
    if ks[r]<2 and ks[s]>0:
     k=list(ks);k[r]+=1;k[s]-=1
     rows.append(idx[tuple(k)]);cols.append(i);v.append((ks[r]+1)*(3-ks[s]))
  rows.append(i);cols.append(i);v.append(diag)
 C=coo_matrix((np.array(v,dtype=np.int64),(rows,cols)),shape=(n,n)).tocsr()
 A=G[:,None]*C.toarray();assert np.array_equal(A,A.T)
 return C
# Independent ladder construction C = Sz(Sz+1)+S- S+.
def cas_alt(inds):
 B1=[k for k in product(range(3),repeat=7)if sum(k)==8];idx1={k:i for i,k in enumerate(B1)}
 R=np.zeros((len(B1),n),dtype=np.int64)
 for i,k in enumerate(B):
  for j in inds:
   if k[j]<2:
    v=list(k);v[j]+=1;R[idx1[tuple(v)],i]+=k[j]+1
 G1=np.array([prod(comb(2,k)for k in v)for v in B1],dtype=np.int64)
 H=R.T@(G1[:,None]*R)
 assert np.max(np.abs(R))<=2 and len(B1)*4*128<2**53
 z=np.array([sum(k[j]-1 for j in inds)for k in B])
 H+=np.diag(G*z*(z+1))
 assert np.all(H%G[:,None]==0)
 return H//G[:,None]
for tet in ((0,1,2,3),(0,4,5,6)):
 for s in [tet,*combinations(tet,3)]:
  assert np.array_equal(cas_alt(s),cas(s).toarray())
print("alternate S+ weighted Gram all ten Casimirs PASS")
C=cas((0,1,2,3))+cas((0,4,5,6))
def proj(T,s,last):
 N=I.copy();d=1
 for k in range(last+1):
  if k!=s:N=mul(N,T-k*(k+1)*I);d*=s*(s+1)-k*(k+1)
 assert (mul(N,N)-d*N).nnz==0 and (mul(T,N)-s*(s+1)*N).nnz==0
 A=G[:,None]*N.toarray();assert np.array_equal(A,A.T)
 return N,d
# P_s(total triple) scaled exact spectral projectors; individual denominator may negative.
Qs=[csr_matrix((n,n),dtype=np.int64)for _ in range(4)];den=[0]*4
for tetra in [(0,1,2,3),(0,4,5,6)]:
 for tri in combinations(tetra,3):
  T=cas(tri);projs=[]
  for s in range(4):
   N,d=proj(T,s,3);projs.append((N,d));Qs[s]+=N;den[s]=4*d
  D=lcm(*(abs(d)for _,d in projs))
  assert (sum((N*(D//d)for N,d in projs),csr_matrix((n,n),dtype=np.int64))-D*I).nnz==0
  assert (sum((s*(s+1)*N*(D//d)for s,(N,d)in enumerate(projs)),csr_matrix((n,n),dtype=np.int64))-D*T).nnz==0
