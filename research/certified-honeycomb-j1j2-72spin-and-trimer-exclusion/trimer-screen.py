import numpy as np
from itertools import product
from scipy.linalg import eigh
from scipy.optimize import minimize
sx=np.array([[0,1],[1,0]])/2;sy=np.array([[0,-1j],[1j,0]])/2;sz=np.diag([.5,-.5]);I=np.eye(2)
S=np.array([np.kron(np.kron(*(A if i==j else I for i in range(2))),A if j==2 else I)for j in range(3)for A in [sx,sy,sz]]).reshape(3,3,8,8)
rng=np.random.default_rng(428)
for J in(.25,.3):
 c=(3*J+1/(4*J))/2
 for ws in [(1,1,J),(1,J,0),(J,J,J),(J,J,0)]:
  A=np.zeros((3,3));H=np.zeros((8,8),complex)
  for(i,j),w in zip([(0,1),(1,2),(0,2)],ws):
   A[i,j]=A[j,i]=w;H+=w*sum(S[i,k]@S[j,k]for k in range(3))
  B=c*np.eye(3)+A/2;C=np.linalg.inv(B)
  def fun(x):
   h=x.reshape(3,3);e,v=eigh(H-2*np.einsum('ij,ijab->ab',h,S),subset_by_index=[0,0]);m=np.einsum('a,ijab,b->ij',v[:,0].conj(),S,v[:,0]).real
   return e[0]+np.sum(h*(C@h)),(2*(C@h-m)).ravel()
  best=1
  for x in [np.zeros(9)]+list(rng.normal(scale=.2,size=(20,9))):
   r=minimize(fun,x,jac=True,method='BFGS',tol=1e-9);best=min(best,r.fun)
  print(J,ws,best/3,flush=True)
