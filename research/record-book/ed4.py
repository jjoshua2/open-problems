"""Exact 4x4 periodic Hubbard energies for n+n electrons at any U (dense in one spin, sparse in the other)."""
import numpy as np, itertools, sys, scipy.sparse as sp
from scipy.sparse.linalg import eigsh, LinearOperator
def setup(n,L=4):
    S=[sum(1<<i for i in c) for c in itertools.combinations(range(L*L),n)]; ix={s:k for k,s in enumerate(S)}; r=[];c=[];v=[]
    bonds=[(x+L*y,(x+dx)%L+L*((y+dy)%L)) for x in range(L) for y in range(L) for dx,dy in((1,0),(0,1))]
    for k,s in enumerate(S):
        for a,b in bonds:
            for i,j in((a,b),(b,a)):
                if s>>i&1 and not s>>j&1:
                    t=s^(1<<i)^(1<<j); lo,hi=min(i,j),max(i,j); sign=(-1)**bin(s>>(lo+1)&((1<<(hi-lo-1))-1)).count('1'); r.append(ix[t]); c.append(k); v.append(-sign)
    T=sp.csr_matrix((v,(r,c)),shape=(len(S),)*2,dtype=float); occ=np.array([[s>>i&1 for i in range(L*L)] for s in S],float); return T,occ@occ.T
def e0(n,Us):
    T,D=setup(n); m=T.shape[0]; out=[]; v0=None
    for U in Us:
        f=lambda x: ((T@x.reshape(m,m))+(T@x.reshape(m,m).T).T+U*D*x.reshape(m,m)).ravel()
        w,v=eigsh(LinearOperator((m*m,)*2,matvec=f,dtype=float),k=1,which='SA',v0=v0,tol=1e-9); v0=v[:,0]; out.append(w[0]/16)
    return out
if __name__=='__main__':
    n=int(sys.argv[1]); Us=[float(x) for x in sys.argv[2:]]
    for U,e in zip(Us,e0(n,Us)): print('4x4 %d+%d U=%g  e=%.7f'%(n,n,U,e),flush=True)
