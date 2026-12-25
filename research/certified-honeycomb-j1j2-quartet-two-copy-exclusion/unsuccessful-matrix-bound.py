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
 for pat in patterns:
  A=np.zeros((N,N));H=np.zeros((16,16),complex)
  for(i,j),k in zip(combinations(range(N),2),pat):
   w=(0,1,J)[k];A[i,j]=A[j,i]=w;H+=w*sum(S[i,t]@S[j,t]for t in range(3))
  B=c*np.eye(N)+A/2;M=H+1.64*np.eye(16);e,V=eigh(M)
  assert min(e)>0
  S0=np.array([[V.conj().T@S[i,k]@V for k in range(3)]for i in range(4)])
  # energy weighted symmetric representation
  Q=np.zeros((16,16),complex)
  T=S0*(np.sqrt(e[:,None])/(e[:,None]+e[None,:]))[None,None,:,:]
  for i,j in product(range(4),repeat=2):
   for k in range(3):Q+=4*B[i,j]*T[i,k].conj().T@T[j,k]
  print(J,pat,'Qmax',np.linalg.eigvalsh(Q).max(),flush=True)
