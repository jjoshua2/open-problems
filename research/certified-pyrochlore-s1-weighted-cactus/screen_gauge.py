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
from scipy.optimize import minimize
from itertools import combinations_with_replacement,combinations
def matrices(abc):
 sp=[1]*4+list(abc)
 A=matrix(sp,[(i,j,1)for i,j in combinations(range(4),2)],0)
 B=matrix(sp,[(i,4+i,1)for i in range(4)],0)
 C=sum(a*(a+1)/2-3 for a in abc)
 return A,B,C
active=[(1,1,1,1),(1,1,1,2),(1,1,2,2),(2,2,2,2)]
ms=[matrices(a)for a in active]
def score(x):
 w,u=x
 if w<=0 or u<0:return 10
 vals=[(min_e(w*A+u*B)+C)/(2*(w+2*u+2)) for A,B,C in ms]
 return -min(vals)
r=minimize(score,[6,2],method='Nelder-Mead',options={'xatol':1e-6,'maxiter':100})
print('opt',r.x,-r.fun,flush=True)
w,u=[round(v,6) for v in r.x];out=[]
for abc in combinations_with_replacement(range(4),4):
 A,B,C=matrices(abc);e=(min_e(w*A+u*B)+C)/(2*(w+2*u+2))
 out.append((e,abc,A.shape[0]));print(w,u,e,abc,A.shape[0],flush=True)
print('min',sorted(out)[:8])
