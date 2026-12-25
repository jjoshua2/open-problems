import numpy as np
from itertools import product,combinations
from scipy.optimize import minimize
from scipy.linalg import eigh
sx=np.array([[0,1],[1,0]])/2;sy=np.array([[0,-1j],[1j,0]])/2;sz=np.diag([.5,-.5]);I=np.eye(2)
def kron(ops):
 x=np.ones((1,1))
 for a in ops:x=np.kron(x,a)
 return x
N=4;S=np.array([[kron([A if i==j else I for i in range(N)])for A in(sx,sy,sz)]for j in range(N)])
rng=np.random.default_rng(416)
patterns=[(0,0,1,0,2,2),(0,0,1,1,0,2),(0,0,1,2,0,2),(0,0,1,2,2,2),(0,0,2,0,2,2),(0,0,2,1,1,2),(0,0,2,2,0,1),(0,0,2,2,0,2),(0,0,2,2,1,1),(0,0,2,2,2,2),(0,1,1,2,2,2),(0,1,2,2,1,0),(0,1,2,2,1,1),(0,2,2,2,2,2),(1,1,1,2,2,2)]
for J in(.25,.3):
 c=(3*J+1/(4*J))/2
 out=[]
 for pat in patterns:
  A=np.zeros((N,N));H=np.zeros((16,16),complex)
  for(i,j),k in zip(combinations(range(N),2),pat):
   w=(0,1,J)[k];A[i,j]=A[j,i]=w;H+=w*sum(S[i,t]@S[j,t]for t in range(3))
  B=c*np.eye(N)+A/2;mine=np.linalg.eigvalsh(B).min()
  if mine<=0:print('B indefinite',J,pat,mine,flush=True);continue
  C=np.linalg.inv(B)
  def fun(x):
   h=x.reshape(N,3);e,v=eigh(H-2*np.einsum('ij,ijab->ab',h,S),subset_by_index=[0,0]);m=np.einsum('a,ijab,b->ij',v[:,0].conj(),S,v[:,0]).real
   return e[0]+np.sum(h*(C@h)),(2*(C@h-m)).ravel()
  best=1;bx=None
  for x in [np.zeros(3*N)]+list(rng.normal(scale=.3,size=(16,3*N))):
   r=minimize(fun,x,jac=True,method='BFGS',tol=1e-9)
   if r.fun<best:best=r.fun;bx=r.x
  print(J,pat,'Bmin',mine,'floor',best/N,flush=True);out.append((best/N,pat,bx.tolist()))
 print('WORST',J,min(out),flush=True)
