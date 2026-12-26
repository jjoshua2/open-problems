import numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from itertools import product,combinations
N=8;S=[s for s in product(range(-1,2),repeat=N)if sum(s)==0];at={s:i for i,s in enumerate(S)};n=len(S);I=sp.eye(n,format='csr')
def SS(i,j):
 row=[];col=[];val=[]
 for k,s in enumerate(S):
  if s[i]*s[j]:row.append(k);col.append(k);val.append(s[i]*s[j])
  for d in(-1,1):
   if -1<=s[i]+d<=1 and -1<=s[j]-d<=1:
    r=list(s);r[i]+=d;r[j]-=d;row.append(at[tuple(r)]);col.append(k);val.append(1)
 return sp.csr_matrix((val,(row,col)),shape=(n,n))
H=sum(SS(i,j)for i,j in combinations(range(4),2))
P=(H+3*I)@(H+I)@(H-2*I)@(H-6*I)/180
R=0*I
for i in range(4):
 s=SS(i,i+4);R+=(s+I)@(s-I)/12
M=R-P
U=-1.526695408
print('n',n,'P nnz',P.nnz,'R nnz',R.nnz,'geom max',eigsh(M,k=1,which='LA',return_eigenvectors=False)[0],flush=True)
best=(100,None,None)
for t in np.geomspace(.01,100,100):
 K=H-3*I-(1+t)*R+t*P;L=eigsh(K,k=1,which='SA',return_eigenvectors=False,tol=1e-9)[0];b=(4*U-L)/(2*t)
 if b<best[0]:best=b,t,L
print('best',best,'sq',best[0]**2,flush=True)
