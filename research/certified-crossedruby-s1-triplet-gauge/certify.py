# Crossed-ruby triangular cluster with translated-zero spin1 pair-triplet projector gauge.
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import isqrt
from collections import defaultdict
import numpy as np
from scipy.sparse import coo_matrix,identity
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky
RING,SPOKE,OUTER,LAM=1242,1000,758,-24
assert RING+OUTER==2*SPOKE and LAM%2==0
TARGET=F(-4043,2500) # -1.6172
assert TARGET>F(-81,50)
NORM=6*SPOKE
Q=1<<18;S=Q*Q
def cert(abc):
 sp=[1]*3+list(abc);ss=[x for x in product(*(range(-a,a+1)for a in sp))if sum(x)==0];ix={x:i for i,x in enumerate(ss)};n=len(ss)
 # Exact core spin1 dot: diag m_i m_j, normalized S+S-/2 amplitude 1.
 X=[]
 for j in range(3):
  k=(j+1)%3;r=[];c=[];v=[]
  for i,m in enumerate(ss):
   r.append(i);c.append(i);v.append(m[j]*m[k])
   for d in (-1,1):
    z=list(m);z[j]+=d;z[k]-=d
    if abs(z[j])<=1 and abs(z[k])<=1:
     r.append(ix[tuple(z)]);c.append(i);v.append(1)
  A=coo_matrix((np.array(v,dtype=np.int64),(r,c)),shape=(n,n)).tocsr()
  assert (A-A.T).nnz==0
  X.append(A)
 # P1(x)=I-(X^2+X)/2. Add Lam[sum outer P1 - sum core P1].
 c0=OUTER*sum(a*(a+1)//2-2 for a in abc)+LAM*(abc.count(1)-3)
 H=RING*sum(X)+(LAM//2)*sum(A@A+A for A in X)+c0*identity(n,dtype=np.int64,format='csr')
 H=H.tocoo();E=defaultdict(lambda:[0,0])
 for i,j,a in zip(H.row,H.col,H.data):
  E[i,j][0]+=int(a)*S;E[i,j][1]+=int(a)*S
 # Add spoke exchanges in normalized core/outer sectors; bound each radical exactly by isqrt.
 for i,m in enumerate(ss):
  for a in range(3):
   for b in (a,(a+1)%3):
    z0=S*SPOKE*m[b]*m[3+a]
    E[i,i][0]+=z0;E[i,i][1]+=z0
    for d in (-1,1):
     z=list(m);z[b]+=d;z[3+a]-=d
     if abs(z[b])<=sp[b] and abs(z[3+a])<=sp[3+a]:
      rad=(sp[b]*(sp[b]+1)-m[b]*(m[b]+d))*(sp[3+a]*(sp[3+a]+1)-m[3+a]*(m[3+a]-d))
      u=S*SPOKE//2;assert rad>0 and 2*u==S*SPOKE
      sq=u*u*rad;l=isqrt(sq);h=l+(l*l<sq);j=ix[tuple(z)]
      E[j,i][0]+=l;E[j,i][1]+=h
 # Subtract exact outward target shift.
 z=F(NORM*TARGET*S);l=z.numerator//z.denominator;h=-(-z.numerator//z.denominator)
 for i in range(n):E[i,i][0]-=h;E[i,i][1]-=l
 assert all(E[j,i]==v for(i,j),v in list(E.items()))
 r,c=map(np.array,zip(*E));lo,hi=map(lambda x:np.array(x,dtype=np.int64),zip(*E.values()))
 mid=(lo.astype(float)+hi.astype(float))/(2*S)
 A=coo_matrix((mid,(r,c)),shape=(n,n)).tocsc()
 approx=float(np.linalg.eigvalsh(A.toarray())[0])
 delta=min(100.,approx/2);assert delta>0
 A=A.toarray();A.flat[::n+1]-=delta
 X=np.rint(cholesky(A,lower=True)*Q);assert np.isfinite(X).all() and np.max(np.abs(X))<2**62
 V=X.astype(np.int64);m=int(np.max(np.abs(V)));assert n*m*m<2**63
 mx=int((V*V).sum(axis=1,dtype=np.int64).max());assert mx<2**53
 P=X@X.T;assert np.isfinite(P).all() and np.array_equal(P,np.rint(P));P=P.astype(np.int64)
 assert np.array_equal(P,P.T)
 diag=r==c;assert diag.sum()==n
 a0=P[r,c].copy();maxentry=max(int(np.max(np.abs(lo))),int(np.max(np.abs(hi))));assert maxentry+mx<2**62
 ld=np.empty(n,dtype=np.int64);ld[r[diag]]=lo[diag]-a0[diag]
 np.abs(P,out=P)
 P[r[~diag],c[~diag]]=np.maximum(np.abs(lo[~diag]-a0[~diag]),np.abs(hi[~diag]-a0[~diag]))
 P.flat[::n+1]=0;assert n*int(P.max())<2**63
 rows=P.sum(axis=1,dtype=np.int64);assert int(rows.max())+int(np.max(np.abs(ld)))<2**63
 margin=int((ld-rows).min());assert margin>0,(abc,approx,margin/S)
 print('exact sector',abc,n,'Gersh margin',F(margin,S),'Cauchy',mx,flush=True)
for abc in combinations_with_replacement(range(3),3):cert(abc)
print('all 10 spin sectors PASS',TARGET,'raw',4*TARGET,'gain',TARGET-F(-81,50))
