import numpy as np
from itertools import combinations
from scipy.optimize import minimize
pat=(0, 1, 1, 2, 2, 2, 2, 1, 1, 2, 0, 1, 1, 0, 2)
ss=np.arange(64);S=np.zeros((6,3,64,64),complex)
for i in range(6):
 S[i,0,ss^(1<<i),ss]=.5;S[i,1,ss^(1<<i),ss]=.5j*(2*(ss>>i&1)-1);S[i,2,ss,ss]=.5*(2*(ss>>i&1)-1)
for J in [.25,.3]:
 A=np.zeros((6,6));H=np.zeros((64,64),complex)
 for(i,j),k in zip(combinations(range(6),2),pat):
  w=(0,1,J)[k];A[i,j]=A[j,i]=w;H+=w*sum(S[i,a]@S[j,a]for a in range(3))
 B=(3*J+1/(4*J))/2*np.eye(6)+A/2
 def f(x):
  h=x.reshape(6,3);O=H-2*np.einsum('ia,iajk->jk',h,S);e,v=np.linalg.eigh(O);m=np.einsum('j,iajk,k->ia',v[:,0].conj(),S,v[:,0]).real
  return e[0]+np.sum(h*np.linalg.solve(B,h)),(2*np.linalg.solve(B,h)-2*m).ravel()
 print(J,'isolated',np.linalg.eigvalsh(H)[0]/6,'B',np.linalg.eigvalsh(B))
 for i in range(5):
  q=minimize(f,np.random.default_rng(i).normal(size=18)*.2,jac=True,method='BFGS',tol=1e-9);print(q.fun/6)
