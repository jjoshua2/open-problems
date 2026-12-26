import numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from itertools import product,combinations
N=7;S=[s for s in product(range(-1,2),repeat=N)if sum(s)==0];at={s:i for i,s in enumerate(S)};n=len(S);I=sp.eye(n,format='csr')
def SS(i,j):
 row=[];col=[];val=[]
 for k,s in enumerate(S):
  if s[i]*s[j]:row.append(k);col.append(k);val.append(s[i]*s[j])
  for d in(-1,1):
   if -1<=s[i]+d<=1 and -1<=s[j]-d<=1:
    r=list(s);r[i]+=d;r[j]-=d;row.append(at[tuple(r)]);col.append(k);val.append(1)
 return sp.csr_matrix((val,(row,col)),shape=(n,n))

HA=sum(SS(i,j)for i,j in combinations((0,1,2,3),2));HB=sum(SS(i,j)for i,j in combinations((0,4,5,6),2))
P=lambda H:(H+3*I)@(H+I)@(H-2*I)@(H-6*I)/180
D=(P(HA)-P(HB))@(P(HA)-P(HB));H=HA+HB;U=-1.526695408
best=(100,None,None)
for t in np.geomspace(.01,100,100):
 L=eigsh(H-t*D,k=1,which='SA',return_eigenvectors=False,tol=1e-9)[0];v=(4*U-L)/(4*t)
 if v<best[0]:best=v,t,L
print('pair',best)
