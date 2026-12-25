from itertools import product,combinations,combinations_with_replacement
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import differential_evolution,minimize
def matrix(sp,edges):
 # sp stores doubled spin; m=s_index-sp/2, all dimensions integral.
 states=[x for x in product(*(range(s+1)for s in sp)) if 2*sum(x)==sum(sp)+(sum(sp)%2)]
 ix={x:i for i,x in enumerate(states)};r=[];c=[];v=[]
 for i,x in enumerate(states):
  z=0.
  for a,b in edges:
   z+=(x[a]-sp[a]/2)*(x[b]-sp[b]/2)
   for d in (-1,1):
    y=list(x);y[a]+=d;y[b]-=d
    if 0<=y[a]<=sp[a] and 0<=y[b]<=sp[b]:
     d1=x[a]*(sp[a]-x[a]+1)if d==-1 else (x[a]+1)*(sp[a]-x[a])
     d2=x[b]*(sp[b]-x[b]+1)if d==1 else (x[b]+1)*(sp[b]-x[b])
     r.append(ix[tuple(y)]);c.append(i);v.append(np.sqrt(d1*d2)/2)
  r.append(i);c.append(i);v.append(z)
 return coo_matrix((v,(r,c)),shape=(len(states),len(states))).tocsr()
def mineig(H):
 return np.linalg.eigvalsh(H.toarray())[0]if H.shape[0]<5 else eigsh(H,k=1,which='SA',return_eigenvectors=False,tol=1e-10)[0]
from scipy.optimize import minimize
from scipy.sparse import identity
ms=[]
for abc in combinations_with_replacement((0,2,4),3):
 sp=[2]*3+list(abc)
 X=[matrix(sp,[(i,(i+1)%3)])for i in range(3)]
 A=sum(X);B=matrix(sp,[(i,3+i)for i in range(3)]+[((i+1)%3,3+i)for i in range(3)])
 I=identity(A.shape[0],format='csr')
 P=sum(I-(x@x+x)/2 for x in X)
 c=sum(a*(a+2)/8-2 for a in abc)
 G=abc.count(2)*I-P
 ms.append((abc,A,B,G,c))
def fun(y,pr=False):
 w,lam=y
 vals=[((mineig(w*A+B+lam*G)+(2-w)*c)/6,abc,A.shape[0])for abc,A,B,G,c in ms]
 if pr:print('w lambda',w,lam,'min',sorted(vals),flush=True)
 return -min(vals)[0]
for a in ((1.2374,0),(1.2374,.1),(1.2374,-.1),(1.2,.3),(1.2,-.3)):
 fun(a,True)
for init in ((1.2374,0.01),(1.2,.2),(1.2,-.2)):
 r=minimize(fun,init,method='Nelder-Mead',options={'xatol':1e-8,'maxiter':200});fun(r.x,True)
