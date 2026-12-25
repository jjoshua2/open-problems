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
M={}
for a in [(1,1,1,1),(1,1,1,2),(1,1,2,2),(1,2,2,2),(2,2,2,2),(0,0,0,0),(0,1,1,1),(0,2,2,2)]:
 M[a]=mats(a)
def pconst(abc,lam):
 # S=0 sign Psum=3, S=1 symmetric0 or mixed1.5, S=2 mixed1.5, S=3 symmetric0.
 return sum(3 if a==0 else (1.5 if a==2 or (a==1 and lam<0) else 0)for a in abc)
def fun(x,pr=False):
 w,u,lam=x
 if w<=0 or u<=0:return 10.
 vals=[((min_e(w*A+u*B-2*lam*P)+C+lam*pconst(a,lam))/(2*(w+2*u+2)),a,A.shape[0])for a,(A,B,C,P)in M.items()]
 if pr:print(x,sorted(vals)[:5],flush=True)
 return -min(vals)[0]
fun([6.82,2.19,0],True)
for z in ((6.82,2.19,.2),(6.82,2.19,-.2),(7,2.3,.5),(7,2.3,-.5)):
 r=minimize(fun,z,method='Nelder-Mead',options={'xatol':1e-6,'maxiter':160});fun(r.x,True)
 # all sector verification only if gain from selected sectors
 if -r.fun> -1.6465:
  w,u,lam=r.x;vals=[]
  for a in combinations_with_replacement(range(4),4):
   A,B,C,P=M.get(a) or mats(a)
   e=(min_e(w*A+u*B-2*lam*P)+C+lam*pconst(a,lam))/(2*(w+2*u+2))
   vals.append((e,a,A.shape[0]))
  print('all35',r.x,sorted(vals)[:8],flush=True)
