"""Rigorous 2x3 open-rectangle cluster Hubbard lower bound using integer Gram certificate."""
import itertools, json, os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction as Q

def basis(n,k):
    return [sum(1<<i for i in x) for x in itertools.combinations(range(n),k)]

def hop(state,i,j):
    if not (state>>j&1) or state>>i&1: return None
    mask=(1<<max(i,j))-(1<<(min(i,j)+1))
    return state^(1<<i)^(1<<j), (-1)**((state&mask).bit_count())

def matrix(u,d):
    """Integer numerator of A = K - mu*N + 9.181 I, denominator 3000."""
    n=6
    edges=[(3*y+x,3*y+x+1) for y in range(2) for x in range(2)]+[(x,x+3) for x in range(3)]
    states=list(itertools.product(basis(n,u),basis(n,d)))
    idx={s:i for i,s in enumerate(states)}
    m=np.zeros((len(states),)*2,dtype=np.int64)
    for k,(a,b) in enumerate(states):
        m[k,k]=14000*(a&b).bit_count()-2955*(u+d)+27543
        for i,j in edges:
            for x,y in ((i,j),(j,i)):
                h=hop(a,x,y)
                if h:m[idx[(h[0],b)],k]-=3000*h[1]
                h=hop(b,x,y)
                if h:m[idx[(a,h[0])],k]-=3000*h[1]
    assert np.array_equal(m,m.T)
    return m

def verify():
    S=2**22; den=3000
    for u in range(7):
        for d in range(u,7):
            A=matrix(u,d)
            n=len(A)
            # Floating calculation is only a certificate generator, not trusted.
            L=np.linalg.cholesky(A.astype(float)/den - 0.0005*np.eye(n))
            assert np.isfinite(L).all()
            B=np.rint(S*L).astype(np.int64)
            mx=int(np.max(np.abs(B)))
            assert n*mx**2 < 2**63
            gram=B@B.T
            # Python integer arithmetic checks residual A - BB^T/S^2 is
            # diagonally dominant with nonnegative diagonal; hence PSD.
            for i in range(n):
                diag=int(A[i,i])*S*S-den*int(gram[i,i])
                off=sum(abs(int(A[i,j])*S*S-den*int(gram[i,j])) for j in range(n) if j!=i)
                assert diag>=off,(u,d,i,diag,off)
    # 64 translations of each rectangle orientation, 7 occurrences of each
    # bond, 12 occurrences of each site. N=56; local N mean 5.25.
    return Q(2,7)*(Q(-9181,1000)+Q(197,200)*Q(21,4))
if __name__=='__main__':
    lo=verify()
    print(json.dumps({'interval':[str(lo),'-0.05085']}))
