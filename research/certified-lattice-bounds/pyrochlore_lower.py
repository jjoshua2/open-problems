"""Rigorous pyrochlore lower bound; exact integer final checks.
QMBL conventions: nearest neighbor S_i.S_j, S=1/2, J=1.
QMBL raw table energies are Pauli units (factor four); report S.S/site.
"""
import numpy as np
from itertools import product, combinations
from collections import Counter
from math import comb, prod

def graph(ext):
    A=np.array([(0,4,4),(4,0,4),(4,4,0)],dtype=int)
    T=np.array([(1,1,1),(1,3,3),(3,1,3),(3,3,1)],dtype=int)
    pos=np.array([np.array(c)@A+t for c in product(*(range(n) for n in ext)) for t in T])
    shifts=np.array([np.array(c)@(np.array(ext)[:,None]*A) for c in product((-1,0,1),repeat=3)])
    hits=sum((np.sum((pos[None,:,:]-pos[:,None,:]+d)**2,axis=-1)==8).astype(int) for d in shifts)
    assert hits.max()==1 and np.all(hits.sum(axis=1)==6)
    N=len(pos)
    edges={(i,j) for i in range(N) for j in range(i+1,N) if hits[i,j]}
    tet=set()
    for a in range(N):
        for b,c,d in combinations(np.flatnonzero(hits[a]),3):
            if hits[b,c] and hits[b,d] and hits[c,d]: tet.add(tuple(sorted((a,b,c,d))))
    assert len(tet)==N//2
    assert Counter(e for t in tet for e in combinations(t,2))==Counter(edges)
    assert Counter(i for t in tet for i in t)=={i:2 for i in range(N)}
    cover=Counter()
    for t in tet:
        neigh=[u for u in tet if u!=t and set(u)&set(t)]
        assert len(neigh)==4 and all(len(set(u)&set(t))==1 for u in neigh)
        assert len(set(i for u in [t]+neigh for i in u))==16
        cover.update({e:3 for e in combinations(t,2)})
        for u in neigh:cover.update(combinations(u,2))
    assert cover=={e:7 for e in edges}
    return N,len(edges),len(tet)

def matrix(k):
    ss=[1]*4+[3]*k+[1]*(4-k)
    basis=[ns for ns in product(*(range(s+1) for s in ss)) if 2*sum(ns)==sum(ss)]
    n=len(basis); ix={s:i for i,s in enumerate(basis)}
    H=np.zeros((n,n),dtype=np.int64)
    bonds=[(i,j,3) for i,j in combinations(range(4),2)]+[(i,4+i,1) for i in range(4)]
    g=[]
    for col,ns in enumerate(basis):
        g.append(3**k//prod(comb(s,n) for s,n in zip(ss,ns)))
        H[col,col]=-12+6*k
        for i,j,w in bonds:
            H[col,col]+=w*(2*ns[i]-ss[i])*(2*ns[j]-ss[j])
            for a,b in [(i,j),(j,i)]:
                if ns[a]<ss[a] and ns[b]>0:
                    ms=list(ns); ms[a]+=1; ms[b]-=1
                    H[ix[tuple(ms)],col]+=2*w*(ss[a]-ns[a])*ns[b]
    # H is 4*cluster Hamiltonian, represented in a polynomial spin basis.
    # positive metric g_i gives symmetric rational matrix via left multiplication.
    # Goal E_cluster >= -8.39188, i.e. H >= -33.56752.
    A=np.array(g,dtype=np.int64)[:,None]*(100000*H+3356752*np.eye(n,dtype=np.int64))
    assert np.array_equal(A,A.T) and min(g)>0
    return A

def cert(A):
    # Floating point merely proposes a factor; the actual PSD check is exact.
    # Use Gram matrix R R^T + a strictly diagonally-dominant symmetric residual.
    scale=100000
    R=np.rint(np.linalg.cholesky(A.astype(float)-np.eye(len(A))*10)*scale).astype(np.int64).astype(object)
    D=A.astype(object)*scale**2-R@R.T
    assert np.array_equal(D,D.T)
    margin=min(D[i,i]-sum(abs(x) for j,x in enumerate(row) if j!=i) for i,row in enumerate(D))
    assert margin>0
    return len(A),margin

if __name__=="__main__":
    for ext in [(2,2,3),(2,2,4),(2,2,6),(2,4,6),(3,3,3),(4,4,4)]: print(ext,graph(ext))
    for k in range(3): print(k,cert(matrix(k)))
    # k>=3: Hstar >= 3*(-1.5) + (4-k)*(-1.5) + k*(-0.5) = -10.5+k >= -7.5.
    # Sum all stars counts each tetra 7 times; there are N/2 stars.
    # E_total / N >= -8.39188 / 14 = -0.59942.
    print("certified lower bound -0.59942/site")

