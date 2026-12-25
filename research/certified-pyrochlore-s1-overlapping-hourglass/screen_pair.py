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
out=[]
for a,b,c in product(range(4),range(4),range(3)):
 if a>b:continue
 # multiply H_i+H_j by 12; divide by 24 for per site.
 sp=[1,1,c,a,b];E=[(0,1,8),(0,2,6),(1,2,6),(0,3,4),(1,4,4)]
 const=2*(c*(c+1)-4)+(a*(a+1)+b*(b+1)-12)
 H=matrix(sp,E,const);e=min_e(H)/24;out.append((e,a,b,c,H.shape[0]))
print(sorted(out)[:8])
