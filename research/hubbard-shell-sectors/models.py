"""Balanced, finite, real Hubbard sectors with t=1. Site x+Lx*y, up before down."""
from itertools import combinations
from typing import NamedTuple
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize_scalar

class Graph(NamedTuple):
    x: int
    y: int
    boundary: str   # O open, P periodic, A antiperiodic (+t across seam)
    n: int          # number of electrons per spin
    tp: float = 0.
    def label(self):
        return f"{self.x}x{self.y}_{self.boundary}_{self.n}_{self.tp:g}"
    def one_body(self):
        L,M,self_bc,_,tp = self
        K=np.zeros((L*M,L*M))
        directions=[(1,0,1.),(0,1,1.)]
        if tp:
            assert L>2 and M>2
            directions.extend([(1,1,tp),(1,-1,tp)])
        for x in range(L):
            for y in range(M):
                for dx,dy,t in directions:
                    a,b=x+dx,y+dy
                    sx=not 0<=a<L
                    sy=not 0<=b<M
                    # Single physical rung on width 2, even when periodic.
                    if sx and (L<=2 or self_bc[0]=='O'): continue
                    if sy and (M<=2 or self_bc[1]=='O'): continue
                    sign=(-1)**((sx and self_bc[0]=='A')+(sy and self_bc[1]=='A'))
                    i,j=x+L*y,a%L+L*(b%M)
                    assert K[i,j]==0 and i!=j
                    K[i,j]=K[j,i]=-t*sign
        return K

def kinetic(K,n):
    """One species via single-particle replacement and the parity of a re-sort."""
    N=len(K)
    occ=np.array(list(combinations(range(N),n)),np.int32)
    bits=np.sum(1<<occ,axis=1)
    index=np.full(1<<N,-1,dtype=np.int32)
    index[bits]=np.arange(len(occ))
    rr,cc,ww=[],[],[]
    for i,j in zip(*np.nonzero(K)):
        lo,hi=sorted((int(i),int(j)))
        source=np.flatnonzero(((bits>>j)&1) & ~((bits>>i)&1))
        dest=index[bits[source]^(1<<i)^(1<<j)]
        phase=1-2*(np.bitwise_count(bits[source]&((1<<hi)-(2<<lo)))%2).astype(float)
        rr.extend(dest); cc.extend(source); ww.extend(K[i,j]*phase)
    mat=sp.csr_matrix((ww,(rr,cc)),shape=(len(occ),)*2)
    return occ,bits,mat

class Model:
    def __init__(self,graph):
        self.spec=graph
        self.N=graph.x*graph.y
        self.K=K=graph.one_body()
        self.occ,bits,k=kinetic(K,graph.n)
        self.bits=bits
        self.d=np.bitwise_count(bits[:,None]&bits[None,:]).ravel().astype(float)
        self.T=sp.kronsum(k,k,format='csr')
        self.T.sort_indices()
        assert (self.T-self.T.T).nnz==0
        delta=self.d.repeat(np.diff(self.T.indptr))-self.d[self.T.indices]
        def part(n):
            A=self.T.copy()
            A.data[delta!=n]=0.
            A.eliminate_zeros()
            return A
        self.splits={i:part(i) for i in (0,1,-1)}
    def H(self,U):
        return self.T+sp.diags(U*self.d,format="csr")
    def slater(self):
        """Use a tie-breaker only inside numerically degenerate groups."""
        w,v=np.linalg.eigh(self.K)
        k=self.spec.n
        groups=np.split(np.arange(self.N),np.flatnonzero(np.diff(w)>1e-9)+1)
        for group in groups:
            if len(group)>1:
                sub=v[:,group]
                diag=np.random.default_rng(954).normal(size=self.N)
                v[:,group]=sub@np.linalg.eigh(sub.T@(diag[:,None]*sub))[1]
        one=np.linalg.det(v[:,:k][self.occ])
        return np.outer(one,one).ravel(), w[k]-w[k-1]
    def solve(self,U,seed=207,k=3):
        H=self.H(U)
        init=np.random.default_rng(seed).standard_normal(len(self.d))
        w,v=eigsh(H,k=k,which='SA',v0=init,tol=5e-12,ncv=max(24,2*k+1))
        err=np.linalg.norm(H@v[:,0]-w[0]*v[:,0])
        assert err<5e-8,err
        return w,v,err

def normalized(x):
    return x/np.linalg.norm(x)

def scale(phi,d,g):
    return normalized(phi*np.exp(-g*d))

def gutz(H,d,phi):
    """Rayleigh optimization, compressing exact matrix elements by doublon number."""
    proj=sp.csr_matrix((phi,(np.arange(len(d)),d.astype(int))),shape=(len(d),int(d.max())+1))
    A=(proj.T@(H@proj)).toarray()
    S=np.diag((proj.T@proj).toarray())
    def objective(g):
        y=np.exp(-g*np.arange(len(S)))
        return (y@A@y)/(S@(y*y))
    sol=minimize_scalar(objective,bounds=(-1.,5.),method='bounded',options={'xatol':1.e-10})
    assert sol.success
    return scale(phi,d,sol.x),sol.x
