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
from scipy.optimize import minimize_scalar
from itertools import product
def reps():
 def orb(a):
  return {a[k:]+a[:k]for k in range(4)}|{a[::-1][k:]+a[::-1][:k]for k in range(4)}
 out=sorted({min(orb(a))for a in product(range(3),repeat=4)})
 assert sum(len(orb(a)) for a in out)==81
 return out
def mats(a):
 sp=[1]*4+list(a)
 A=matrix(sp,[(i,(i+1)%4,1)for i in range(4)],0)
 B=matrix(sp,[(i,4+i,1)for i in range(4)]+[((i+1)%4,4+i,1)for i in range(4)],0)
 c=sum(a*(a+1)/2-2 for a in a)
 return A,B,c
M=[(a,*mats(a))for a in reps()]
def eval(w,pr=False):
 vals=[((min_e(w*A+B)+(2-w)*c)/8,a,A.shape[0])for a,A,B,c in M]
 if pr:print('loop w',w,sorted(vals)[:8],flush=True)
 return sorted(vals)
for w in (1.,1.2,1.4,1.6,1.8):eval(w,True)
# optimize scalar on limiting sectors gleaned; recheck all
sel={a for w in (1.2,1.4,1.6)for e,a,n in eval(w)[:3]}
def f(w):
 return -min((min_e(w*A+B)+(2-w)*c)/8 for a,A,B,c in M if a in sel)
z=minimize_scalar(f,bounds=(1,1.9),method='bounded',options={'xatol':1e-6})
eval(z.x,True)
print('best screen',z.x,-z.fun)
