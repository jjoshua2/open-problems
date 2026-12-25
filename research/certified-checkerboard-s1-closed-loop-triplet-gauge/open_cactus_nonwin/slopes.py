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
from scipy.sparse import identity
from scipy.optimize import minimize
from itertools import combinations_with_replacement,combinations
def mats(abc):
 sp=[1]*4+list(abc)
 A=matrix(sp,[(i,j,1)for i,j in combinations(range(4),2)],0)
 B=matrix(sp,[(i,4+i,1)for i in range(len(abc))],0)
 C=sum(a*(a+1)/2-3 for a in abc)
 # Central P1 sum = (6 I - sum_S4 transpositions)/2 in spin-one tensor basis.
 ss=[t for t in product(*(range(-a,a+1)for a in sp))if sum(t)==0]
 ix={m:i for i,m in enumerate(ss)};r=[];c=[]
 for k,x in enumerate(ss):
  for i,j in combinations(range(4),2):
   y=list(x);y[i],y[j]=y[j],y[i];r.append(ix[tuple(y)]);c.append(k)
 T=coo_matrix((np.ones(len(r)),(r,c)),shape=A.shape).tocsr()
 P=3*identity(A.shape[0],format='csr')-T/2
 return A,B,C,P
from scipy.sparse.linalg import eigsh
for a in ((1,1,1,1),(2,2,2,2)):
 A,B,C,P=mats(a);w=6.82432862;u=2.18957647
 e,v=eigsh(w*A+u*B,k=1,which='SA',tol=1e-10);x=v[:,0]
 p=x@(P@x)
 print(a,'core p1 sum',p,'lambda positive slope',(0 if a[0]==1 else 6)-2*p,'negative slope',6-2*p)
