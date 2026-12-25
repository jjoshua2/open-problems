import numpy as np
from itertools import combinations,combinations_with_replacement,product
from functools import lru_cache
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from fractions import Fraction as F
from math import sqrt
patterns=[(0,0,1,0,2,2),(0,0,1,1,0,2),(0,0,1,2,0,2),(0,0,1,2,2,2),(0,0,2,0,2,2),(0,0,2,1,1,2),(0,0,2,2,0,1),(0,0,2,2,0,2),(0,0,2,2,1,1),(0,0,2,2,2,2),(0,1,1,2,2,2),(0,1,2,2,1,0),(0,1,2,2,1,1),(0,2,2,2,2,2),(1,1,1,2,2,2)]
z=np.array([[(p>>i&1)*2-1 for i in range(4)]for p in range(16)],np.int64);m=z.sum(axis=1)//2
@lru_cache(None)
def states(k):
 n=[tuple(np.bincount(x,minlength=16))for x in combinations_with_replacement(range(16),k)if sum(m[p]for p in x)==0]
 return n,{s:i for i,s in enumerate(n)}
def make(J,pat,k):
 c=(3*J+1/(4*J))/2;A=np.zeros((4,4));W=np.zeros((16,16));Hdiag=np.zeros(16);single=[[]for _ in range(16)]
 for(i,j),t in zip(combinations(range(4),2),pat):
  w=(0,1,J)[t];A[i,j]=A[j,i]=w
  for p in range(16):
   Hdiag[p]+=w*z[p,i]*z[p,j]/4
   if w and z[p,i]!=z[p,j]:single[p].append((p^(1<<i)^(1<<j),w/2))
 B=c*np.eye(4)+A/2;W=-z@B@z.T/4
 trans={}
 for r,s in product(range(16),repeat=2):
  out=[]
  for i,j in product(range(4),repeat=2):
   if B[i,j] and z[r,i]!=z[s,j]:out.append((r^(1<<i),s^(1<<j),-B[i,j]/2))
  trans[r,s]=out
 st,idx=states(k);row=[];col=[];data=[]
 for j,n0 in enumerate(st):
  n=list(n0);occ=[i for i,v in enumerate(n)if v];e=0
  for r in occ:
   e+=n[r]*Hdiag[r]/k
   for p,w in single[r]:
    a=n[r];n[r]-=1;a*=n[p]+1;n[p]+=1
    row.append(idx[tuple(n)]);col.append(j);data.append(w*sqrt(a)/k)
    n[p]-=1;n[r]+=1
   for s in occ:
    a=n[r]*(n[s]-(r==s))
    if not a:continue
    e+=a*W[r,s]/(k*(k-1))
    n[r]-=1;n[s]-=1
    for p,q,w in trans[r,s]:
     b=n[q]+1;n[q]+=1;b*=n[p]+1;n[p]+=1
     row.append(idx[tuple(n)]);col.append(j);data.append(w*sqrt(a*b)/(k*(k-1)))
     n[p]-=1;n[q]-=1
    n[r]+=1;n[s]+=1
  row.append(j);col.append(j);data.append(e)
 H=coo_matrix((data,(row,col)),shape=(len(st),)*2).tocsr();diff=H-H.T;assert not diff.nnz or np.max(abs(diff.data))<1e-10
 e=eigsh(H,k=1,which='SA',tol=1e-9,return_eigenvectors=False)[0]
 return e/4,len(st)
for J in(.25,.3):
 for k in(2,3,4):
  vals=[]
  for pat in patterns:
   e,d=make(J,pat,k);vals.append((e,pat))
  print('J',J,'copies',k,'dim',d,'worst',min(vals),'pass -0.41',sum(x>-.41 for x,p in vals),flush=True)
