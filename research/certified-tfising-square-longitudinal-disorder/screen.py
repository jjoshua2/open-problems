import numpy as np
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import eigsh,cg,LinearOperator
def calc(S,h):
 n=len(S);N=1<<n;b=np.arange(N);z=1-2*((b[:,None]>>np.arange(n))&1)
 E=[(i,j) for i in range(n) for j in range(i) if sum(abs(S[i][k]-S[j][k]) for k in range(2))==1]
 d=np.array([4-sum(i in e for e in E) for i in range(n)])
 A=diags(-sum((z[:,i]*z[:,j] for i,j in E),np.zeros(N)))+coo_matrix((np.full(n*N,-h),(np.tile(b,n),np.concatenate([b^(1<<i) for i in range(n)]))),shape=(N,N)).tocsr()
 e,v=eigsh(A,k=1,which='SA',tol=1e-11);v=v[:,0];u=z[:,S.index((0,0))]*v
 y,info=cg(LinearOperator((N,N),matvec=lambda x:A@x-e[0]*x+v*np.dot(v,x)),u,rtol=1e-10)
 return 2*np.dot((z@d)*v,y),info
shapes={'one':[(0,0)],'dimer':[(0,0),(1,0)],'cross':[(0,0),(1,0),(-1,0),(0,1),(0,-1)],'3x3':[(i,j) for i in [-1,0,1] for j in [-1,0,1]],'diamond13':[(i,j) for i in range(-2,3) for j in range(-2,3) if abs(i)+abs(j)<=2],'4x4':[(i,j) for i in range(-1,3) for j in range(-1,3)]}
for name,S in shapes.items():
 for h in [3.05,3.2,3.5,4]:
  print(name,h,calc(S,h),flush=True)
