# Exact directed certificate for 3-hourglass cover, spin1 pyrochlore.
# Numeric Cholesky is an untrusted witness proposal; residual checked by exact integer products and Gershgorin.
from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from math import isqrt
import numpy as np
from scipy.linalg import cholesky
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
import time
TARGET=F(-413,250) # −1.652 physical/site
assert TARGET>F(-5,3)
S=1<<44; Q=1<<22
def build(abc):
 sp=[1]*4+list(abc);E=[(i,j,6+2*((i<3)+(j<3)))for i,j in combinations(range(4),2)]
 E += [(i,4+i,4)for i in range(3)]
 const=sum(a*(a+1)-6 for a in abc)
 ss=[t for t in product(*(range(-a,a+1)for a in sp))if sum(t)==0]; ix={m:i for i,m in enumerate(ss)}
 # K=12 times three-hourglass sum; K/36 physical site lower.
 n=len(ss);r=[];c=[];v=[];lo=[];hi=[]
 for i,m in enumerate(ss):
  diag=F(const)-36*TARGET
  for a,b,w in E:
   diag+=w*m[a]*m[b]
   for d in (-1,1):
    z=list(m);z[a]+=d;z[b]-=d
    if abs(z[a])<=sp[a] and abs(z[b])<=sp[b]:
     rad=(sp[a]*(sp[a]+1)-m[a]*(m[a]+d))*(sp[b]*(sp[b]+1)-m[b]*(m[b]-d))
     assert w%2==0 and rad>0
     # exact floor/ceil of S*w/2*sqrt(rad)
     u=S*(w//2);sq=u*u*rad;l=isqrt(sq);h=l+(l*l<sq)
     r.append(ix[tuple(z)]);c.append(i);v.append((l+h)/(2*S));lo.append(l);hi.append(h)
  l=diag.numerator*S//diag.denominator;h=-(-diag.numerator*S//diag.denominator)
  r.append(i);c.append(i);v.append((l+h)/(2*S));lo.append(l);hi.append(h)
 assert len(set(zip(r,c)))==len(r) # no duplicate matrix entries
 a=coo_matrix((v,(r,c)),shape=(n,n)).tocsc()
 assert (a-a.T).nnz==0
 exact={(i,j):(l,h) for i,j,l,h in zip(r,c,lo,hi)}
 assert all(exact[j,i]==v for (i,j),v in exact.items())
 return a,np.array(r),np.array(c),np.array(lo,dtype=np.int64),np.array(hi,dtype=np.int64)
def cert(abc):
 t=time.monotonic();a,r,c,lo,hi=build(abc);n=a.shape[0]
 # Choose proposal shift with numerical min eigen, no trust in eigensolve or Cholesky.
 approx=float(eigsh(a,k=1,which='SA',return_eigenvectors=False,tol=1e-9,v0=np.ones(n))[0])
 delta=min(1.0,approx/2);assert delta>0
 A=a.toarray();A.flat[::n+1]-=delta
 L=cholesky(A,lower=True,check_finite=True,overwrite_a=True)
 W=np.rint(L*Q);assert np.isfinite(W).all() and np.max(np.abs(W))<2**62
 V=W.astype(np.int64);del W,L,A
 # Every represented input exact integer, every multiply and every signed partial
 # sum exactly representable in binary64: Cauchy row squared norm <2^53.
 m=int(np.abs(V).max(initial=0));assert n*m*m<2**63
 maxnorm=int(np.sum(V*V,axis=1,dtype=np.int64).max())
 assert maxnorm<2**53
 X=V.astype(np.float64);P=X@X.T;del X,V
 assert np.isfinite(P).all() and np.array_equal(P,np.rint(P))
 R=P.astype(np.int64);del P
 assert np.array_equal(R,R.T)
 # R initially |P|; replace known nonzero Hshift entries by interval distance.
 # For diagonal we require lower bound; for offdiagonal use max(|lo-P|,|hi-P|).
 a0=R[r,c].copy()
 diag=r==c
 assert diag.sum()==n and set(r[diag])==set(range(n))
 lower_diag=np.empty(n,dtype=np.int64);lower_diag[r[diag]]=lo[diag]-a0[diag]
 assert maxnorm+max(abs(int(lo.min())),abs(int(hi.max())))<2**62
 np.abs(R,out=R)
 R[r[~diag],c[~diag]]=np.maximum(np.abs(lo[~diag]-a0[~diag]),np.abs(hi[~diag]-a0[~diag]))
 R.flat[::n+1]=0
 m=int(R.max());assert n*m<2**63
 rowsums=R.sum(axis=1,dtype=np.int64)
 assert int(rowsums.max())+int(np.abs(lower_diag).max())<2**63
 margin=int(np.min(lower_diag-rowsums))
 assert margin>0, (abc,n,approx,delta,margin/S)
 # symmetric residual Kshift - VV^T/S strictly positive by diagonal dominance.
 print(abc,n,'lower exact residual margin',F(margin,S),float(F(margin,S)),'Cauchy',maxnorm,'seconds',round(time.monotonic()-t,3),flush=True)
 return n,margin
if __name__=='__main__':
 rows=[cert(abc)for abc in combinations_with_replacement(range(4),3)]
 assert len(rows)==20
 print('all 20 effective spin sectors exact Gershgorin PSD PASS; target',TARGET,flush=True)
