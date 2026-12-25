import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh,cg
from fractions import Fraction as F
import json,time
def model(S,h):
 n=len(S);N=1<<(n-1);B=np.arange(N,dtype=np.int32);count=np.zeros(N,dtype=np.int8)
 for i in range(n-1): count+=(B>>i&1).astype(np.int8)
 E=[(i,j) for i in range(n) for j in range(i) if sum(abs(S[i][k]-S[j][k]) for k in range(2))==1]
 d=np.array([4-sum(i in e for e in E) for i in range(n)],dtype=np.int64);masks=[((1<<i)^(1<<j))&(N-1) for i,j in E]
 diag=[-h*(n-2*(count+((count+p)&1)).astype(np.int64)) for p in (0,1)]
 def mv(x,p):
  y=diag[p]*x
  for m in masks:y-=x[B^m]
  return y
 A=[LinearOperator((N,N),matvec=lambda x,p=p:mv(x,p),dtype=np.float64) for p in (0,1)]
 v0=np.zeros(N);v0[0]=1
 e,v=eigsh(A[0],k=1,which='SA',tol=1e-10,v0=v0,ncv=16);v=np.abs(v[:,0]);u=v[B^((1<<S.index((0,0)))&(N-1))];W=np.zeros(N)
 for i,w in enumerate(d):
  if w:W+=w*v[B^((1<<i)&(N-1))]
 y,info=cg(LinearOperator((N,N),matvec=lambda x:mv(x,1)-e[0]*x,dtype=np.float64),u,rtol=1e-9,maxiter=500);assert info==0
 print(json.dumps(dict(n=n,h=h,q=2*float(W@y),E=float(e[0]),minp=float(v.min()),edges=len(E),sites=S)),flush=True)
shapes=[[(i,j) for i in range(-1,3) for j in range(-2,3)],[(i,j) for i in range(-2,3) for j in range(-2,3) if abs(i)+abs(j)<4]]
for S in shapes:
 for h in [3.3,3.32,3.34]:
  t=time.perf_counter();model(S,h);print('seconds',time.perf_counter()-t,flush=True)
