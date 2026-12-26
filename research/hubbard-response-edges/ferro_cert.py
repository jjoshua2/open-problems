"""Exact dyadic Gram checks for strong-coupling saturation on the 4x3 torus.

Use ordinary binary64 dot products (reference BLAS or the tested OpenBLAS).
Do not run Python with assertions disabled. No floating Cholesky error model
or approximate eigenvalue enters the positivity tests.
"""
import numpy as np
import time,csv
from scipy.linalg import cholesky
from scipy.linalg.blas import dsyrk,dsyr2k
from ferro import matrices,parts,low

DEN=2**19
HI=6037149
LO=HI-1
S=2**19
R=2**20
SHIFT=2.**-20

def strict(M,W,d,z,num,den,c):
    # A = B^T(10T + 10U D + c I)B in hopping units, plus zz^T
    # only for the block with the exact eigenvector. M already includes 10.
    n=len(W)
    assert den in (1,DEN) and n<=3200 and 0<num<14*den and max(W)<=16
    A=M.toarray().astype(float,order='F')
    A.flat[::n+1]+=W*(c+10*num*d/den)
    if z.any():A+=np.outer(z,z)
    assert np.array_equal(A,A.T)
    assert abs(A).max()<10000
    # A*S^2 is integral. Keep only the lower triangle throughout.
    D=np.tril((A*(S*S)).astype(np.int64))
    A.flat[::n+1]-=SHIFT
    L=cholesky(A,lower=True,overwrite_a=True,check_finite=False)
    del A
    L*=S
    P=np.rint(L)
    L-=P
    L*=R
    np.rint(L,out=L)
    # P and L are integer-valued arrays. All intermediate absolute sums
    # in PP^T, PL^T + LP^T and LL^T are below 2^53 by Cauchy-Schwarz.
    for X in (P,L):
        assert np.isfinite(X).all() and abs(X).max()<2**26
        assert np.array_equal(X,np.rint(X))
        v=X.astype(np.int64)
        assert (v*v).sum(1).max()<2**52
        del v
    del X
    # dsyrk / dsyr2k update only their lower triangles. Fresh C is zero.
    def subtract(gram):
        for i in range(0,n,128):
            t=slice(i,i+128)
            g=gram[t]
            assert (g==np.rint(g)).all()
            D[t]-=g.astype(np.int64)
    subtract(dsyrk(1.,P,lower=1))
    assert abs(D).max()<2**42
    D*=R
    subtract(dsyr2k(1.,P,L,lower=1))
    assert abs(D).max()<2**42
    D*=R
    subtract(dsyrk(1.,L,lower=1))
    del P,L
    # D = 2^78 A - (R P + L)(R P + L)^T, stored lower.
    diag=D.diagonal().copy()
    assert min(diag)>0 and max(diag)<2**61
    np.fill_diagonal(D,0)
    np.abs(D,out=D)
    assert D.max()<2**50
    off=D.sum(axis=0)+D.sum(axis=1)
    assert np.all(diag>off)
    return int(diag.min()),int(off.max()),int((diag-off).min())

def negative(M,W,d,num,den,c,label):
    _,v=low(M,W,d,num/den)
    # Find a rational witness. Check its sign independently in integer arithmetic.
    a=np.rint(v[:,0]*2**32).astype(np.int64)
    # Python integers throughout the quadratic form.
    x=list(map(int,a))
    diag=sum(b*b*int(w)*(c*den+10*num*int(k)) for b,w,k in zip(x,W,d))
    t=M.tocoo()
    kin=sum(int(b)*x[i]*x[j] for i,j,b in zip(t.row,t.col,t.data))
    q=den*kin+diag
    assert q<0
    print('strict negative',label,q,flush=True)
    return x

def certify():
    if not __debug__:raise RuntimeError('Assertions are required')
    m,T,D,f=matrices()
    assert max(abs(f))==1 and f@f==8640
    seen=[];witness=[];start=time.time()
    with open('ferro_positive.csv','w') as file:
        writer=csv.writer(file,lineterminator='\n')
        writer.writerow(['test','block','signs','dimension','pinned','min_diagonal','max_offsum','min_margin'])
        for i,sig,B,ids,M,W,d,z in parts(m,T,D,f):
            if z.any():seen.append(i)
            if i==6:
                witness=list(zip(negative(M,W,d,LO,DEN,112,'low U endpoint'),negative(M,W,d,7,1,113,'U=7')))
                with open('ferro_negative.csv','w') as out:
                    w=csv.writer(out,lineterminator='\n')
                    w.writerow(['leader','below_transition','U7'])
                    w.writerows((int(leader),a,b) for leader,(a,b) in zip(ids,witness))
            for label,num,den,c,q in [('saturation',HI,DEN,112,z)]+([('U7_start',7,1,113,z)] if i==0 else []):
                margin=strict(M,W,d,q,num,den,c)
                writer.writerow([label,i,sig,len(W),int(q.any()),*margin])
                file.flush()
                print(label,i,len(W),margin,'wall',round(time.time()-start,1),flush=True)
    assert seen==[7] and len(witness)==3028
    print('All blocks passed.',LO,DEN,HI,flush=True)
if __name__=='__main__':certify()
