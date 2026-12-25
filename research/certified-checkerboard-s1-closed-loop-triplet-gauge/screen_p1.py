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
from itertools import combinations_with_replacement
def reps():
 def orb(a):
  return {a[k:]+a[:k]for k in range(4)}|{a[::-1][k:]+a[::-1][:k]for k in range(4)}
 out=sorted({min(orb(a))for a in product(range(3),repeat=4)})
 assert sum(len(orb(a))for a in out)==81
 return out
def mats(a):
 sp=[1]*4+list(a)
 A=matrix(sp,[(i,(i+1)%4,1)for i in range(4)],0)
 B=matrix(sp,[(i,4+i,1)for i in range(4)]+[((i+1)%4,4+i,1)for i in range(4)],0)
 c=sum(j*(j+1)/2-2 for j in a)
 ss=[t for t in product(*(range(-a,a+1)for a in sp))if sum(t)==0];ix={t:i for i,t in enumerate(ss)};rr=[];cc=[]
 for i,x in enumerate(ss):
  for j in range(4):
   k=(j+1)%4;y=list(x);y[j],y[k]=y[k],y[j];rr.append(ix[tuple(y)]);cc.append(i)
 I=identity(A.shape[0],format='csr')
 P=2*I-coo_matrix((np.ones(len(rr))/2,(rr,cc)),shape=A.shape).tocsr()
 G=a.count(1)*I-P
 return A,B,c,G
# First gauge P1_outer-P1_ring, same physical side-bonds once each globally, zero diagonal role.
M={a:mats(a)for a in [(0,0,0,0),(0,2,0,2),(2,2,2,2),(0,2,1,2),(0,1,0,1),(1,1,1,1)]}
def fun(x,pr=False):
 w,lam=x
 vals=[((min_e(w*A+B+lam*G)+(2-w)*c)/8,a,A.shape[0])for a,(A,B,c,G)in M.items()]
 if pr:print(x,sorted(vals)[:5],flush=True)
 return -min(vals)[0]
for x in ((1.34948,0),(1.34948,.15),(1.34948,-.15)):fun(x,True)
r=minimize(fun,[1.34948,.02],method='Nelder-Mead',options={'xatol':1e-6,'maxiter':65});fun(r.x,True)
# selected-sector min is already an upper on full min at point; check all if threshold close
if -r.fun>=-1.6565:
 for a in reps():
  if a not in M:M[a]=mats(a)
 fun(r.x,True)
print('screen stop criterion threshold -1.6565 vs active -1.6465',r.success)
