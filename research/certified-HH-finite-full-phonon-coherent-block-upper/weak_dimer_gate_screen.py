import numpy as np
from scipy.optimize import minimize
from itertools import combinations
from functools import lru_cache
p=np.pi
def op(n,i,j):
 M=np.zeros((1<<n,1<<n))
 for b in range(1<<n):
  if not (b>>j&1):continue
  c=b^(1<<j);sg=(-1)**((b&((1<<j)-1)).bit_count())
  if c>>i&1:continue
  sg*=(-1)**((c&((1<<i)-1)).bit_count());M[c|(1<<i),b]=sg
 return M
def hop(n,a,b):
 M=sum(op(n,2*a+s,2*b+s) for s in (0,1));return -M-M.T
def nmat(n,i):return np.diag([(b>>(2*i)&1)+(b>>(2*i+1)&1)-1 for b in range(1<<n)])
def dmat(n,i):return np.diag([(b>>(2*i)&1)*(b>>(2*i+1)&1) for b in range(1<<n)])
K2=hop(4,0,1);K4=hop(8,1,2)
d=np.zeros(16);d[[3,12]]=1
s=K2@d/2
assert np.dot(s,s)==2 and np.dot(d,d)==2
A=(np.outer(s,s)+np.outer(d,d))/2
B=(np.outer(d,s)-np.outer(s,d))/2
def U(th):return np.eye(16)+(np.cos(th)-1)*A+np.sin(th)*B
def rho(pos):
 n=2*len(pos);C=np.zeros((n,n))
 for i,x in enumerate(pos):
  for j,y in enumerate(pos):
   a=x-y;z=.5 if a==0 else np.sin(np.pi*a/2)/(np.pi*a)
   for t in [0,1]:C[2*i+t,2*j+t]=z
 M=np.linalg.solve(np.eye(n)-C,C);norm=np.linalg.det(np.eye(n)-C)
 R=np.zeros((1<<n,1<<n));inds=[tuple(i for i in range(n) if b>>i&1) for b in range(1<<n)]
 for k in range(n+1):
  for a in combinations(range(n),k):
   b=sum(1<<i for i in a)
   for aa in combinations(range(n),k):
    bb=sum(1<<i for i in aa)
    # zero unless same species, det automatically; optimize
    if sum(i%2 for i in a)!=sum(i%2 for i in aa):continue
    R[b,bb]=norm*np.linalg.det(M[np.ix_(a,aa)])
 assert abs(np.trace(R)-1)<1e-8
 return R
R2=rho([0,1]);R4=rho([0,1,2,3])
@lru_cache(None)
def RR(r):return rho([0,1,2*r,2*r+1])
def tr(M,R):return np.sum(M*R.T)
def info(th,m):
 G=U(th);G4=np.kron(G,G)
 rr=G@R2@G.T;rr4=G4@R4@G4.T
 K=(tr(K2,rr)+tr(K4,rr4))/2
 D=(tr(dmat(4,0),rr)+tr(dmat(4,1),rr))/2
 C=[2*D]
 q=[G.T@nmat(4,i)@G for i in (0,1)]
 for j in range(1,2*m+1):
  z=0
  for i in [0,1]:
   d0=(i+j)//2;k=(i+j)%2
   if d0==0:z+=tr(q[i]@q[k],R2)
   else:z+=tr(np.kron(q[k],q[i]),RR(d0))
  C.append(z/2)
 return K,D,np.array(C)
def solve(U0,m):
 x=np.arange(-m,m+1);cache={}
 def fun(v):
  th=v[0];a=v[1:]
  if th not in cache:cache[th]=info(th,m)
  K,D,C=cache[th];A=C[np.abs(x[:,None]-x[None,:])];c=C[np.abs(x)]
  dv=np.diff(np.r_[0,a,0])
  return K*np.exp(-.5*dv@dv)+U0*D-.04+.25*a@A@a-.2*c@a
 z0=np.zeros(2*m+2);z0[m+1]=.05
 z=minimize(fun,z0,method='BFGS',tol=1e-9)
 print('RESULT',U0,m,z.fun,'theta',z.x[0],'a',z.x[1:].tolist(),z.success,flush=True)
for U0 in [.2,1,2]:
 for m in [0,1,2,3,5]:
  solve(U0,m)
