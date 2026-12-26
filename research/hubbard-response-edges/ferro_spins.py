"""Prove which spin wins at U=3 and U=7 using integer spin witnesses and dyadic Gram tests."""
import numpy as np
from scipy.linalg import cholesky
from scipy.linalg.blas import dsyrk
from itertools import combinations
import csv,time
from ferro import matrices,parts
from ferro_cert import strict,negative
from spin_repair import raising

def pins(m):
    u=raising(m,3).astype(np.int64)
    v=raising(m,4).astype(np.int64)
    x=np.arange(12)%4;y=np.arange(12)//4
    V=np.stack([np.ones(12,int),np.array([1,0,-1,0])[x],np.array([0,1,0,-1])[x],
        np.array([2,-1,-1])[y],np.array([0,1,-1])[y]],-1)
    a=np.rint(np.linalg.det(V[m.occ,:3])).astype(np.int64)
    b=np.rint(np.linalg.det(V[np.array(list(combinations(range(12),5)))])).astype(np.int64)
    p0=np.outer(a,a).ravel()
    p2=u.T@(v.T@np.repeat(b,12))
    for s,p in [(0,p0),(2,p2)]:
        p//=np.gcd.reduce(p)
        assert np.any(p) and max(abs(p))<100
        assert np.array_equal(u.T@(u@p),s*(s+1)*p)
    return {0:p0,6:p2}

def check(M,W,d,z,U,c):
    # All entries of A are integers. Use a coarser Gram decomposition far from zero.
    n=len(W)
    assert n<=3200 and max(abs(z))<=32
    A=M.toarray().astype(np.float64,order='F')
    A.flat[::n+1]+=W*(c+10*U*d)
    if z.any():A+=np.outer(z,z)
    assert np.array_equal(A,A.T) and abs(A).max()<10000
    Q=2**19
    D=np.tril((A*(Q*Q)).astype(np.int64))
    A.flat[::n+1]-=.375
    L=cholesky(A,lower=True,check_finite=False,overwrite_a=True)
    del A
    L*=Q
    np.rint(L,out=L)
    assert abs(L).max()<50000000
    p=L.astype(np.int64)
    assert np.array_equal(p,L) and (p*p).sum(1).max()<2**52
    del p
    h=dsyrk(1.,L,lower=1)
    for j in range(0,n,128):
        t=slice(j,j+128)
        D[t]-=h[t].astype(np.int64)
    diag=D.diagonal().copy()
    assert diag.min()>0
    np.fill_diagonal(D,0)
    np.abs(D,out=D)
    assert D.max()<2**50
    sums=D.sum(0)+D.sum(1)
    assert min(diag-sums)>0
    return int(diag.min()),int(sums.max()),int(min(diag-sums))

def main():
    if not __debug__:raise RuntimeError('Assertions are required')
    m,T,D,f=matrices()
    p=pins(m)
    start=time.time()
    with open('spin_positive.csv','w') as file:
        out=csv.writer(file,lineterminator='\n')
        out.writerow(['U','block','signs','dim','pinned','scale_power','min_diag','max_offsum','min_margin'])
        for i,sig,B,ids,M,W,d,z in parts(m,T,D,f):
            for U,c,target in [(3,120,0),(7,113,6)]:
                q=np.zeros_like(z)
                if i==target:
                    assert np.array_equal(B@p[i][ids],p[i])
                    q=B.T@p[i]
                    q//=np.gcd.reduce(q)
                    witness=negative(M,W,d,U,1,c,'spin_'+str(U))
                    with open('spin_negative_'+str(U)+'.csv','w') as v:
                        w=csv.writer(v,lineterminator='\n')
                        w.writerow(['leader','coordinate']);w.writerows(zip(ids,witness))
                try:
                    margin=check(M,W,d,q,U,c)
                    bits=38
                except (np.linalg.LinAlgError,AssertionError):
                    print('finer certificate',U,i,flush=True)
                    margin=strict(M,W,d,q,U,1,c)
                    bits=78
                out.writerow([U,i,sig,len(ids),int(q.any()),bits,*margin])
                print(U,i,bits,margin[-1],round(time.time()-start,1),flush=True)
                file.flush()
    print('All 32 blocks passed.',flush=True)
if __name__=='__main__':main()
