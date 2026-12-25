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
from itertools import combinations_with_replacement,combinations
w=6.82;u=2.19
def mat(abc,w,u):
 sp=[1]*4+list(abc);E=[(i,j,w)for i,j in combinations(range(4),2)]+[(i,4+i,u)for i in range(len(abc))]
 return matrix(sp,E,sum(a*(a+1)/2-3 for a in abc))
bounds={}
for abc in combinations_with_replacement(range(4),3):
 bounds[abc]=min_e(mat(abc,3*w/4,u));print('3sect',abc,bounds[abc],flush=True)
out=[]
for abc in combinations_with_replacement(range(4),4):
 l=sum(bounds[abc[:i]+abc[i+1:]]for i in range(4))/(6*(w+2*u+2))
 if l>=-1.6465:continue
 H=mat(abc,w,u);e=min_e(H)/(2*(w+2*u+2));out.append((e,abc,H.shape[0]))
 print('direct needed',abc,l,e,H.shape[0],flush=True)
print('min',sorted(out)[:10])
