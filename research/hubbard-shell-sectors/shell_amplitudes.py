"""Real double-precision shell superpositions after a common linear orbital map.
No division by a selected determinant. For one electron or one hole in each
of two active orbital groups. See README for layout and constraints.
"""
import numpy as np
from scipy.linalg.lapack import dgeqrf,dormqr

def _complement(matrix):
    """Return log volume, orientation and the last two full-Q columns."""
    n,k=matrix.shape
    assert n==k+2
    end=np.eye(n,2,k=-k,order='F')
    if k==0: return 0.,1.,end
    fact,tau,_,info=dgeqrf(matrix,lwork=max(1,64*k))
    if info!=0: raise ValueError(f'geqrf info={info}')
    diag=fact.diagonal()
    if np.any(diag==0.):return -np.inf,0.,end
    # Every nontrivial real Householder reflection contributes -1.
    orient=(-1.)**np.count_nonzero(tau)*np.sign(diag).prod()
    Q,_,info=dormqr('L','N',fact,tau,end,lwork=4096)
    if info!=0:raise ValueError(f'ormqr info={info}')
    return np.log(abs(diag)).sum(),orient,Q

def table(core,left,right,mode='particle'):
    """Return (log_scale, L) where det_ij = exp(log_scale) * L[i,j].

    particle: columns [core, left_i, right_j]
    hole: columns [core, all left except i, all right except j], in displayed order.
    Each array has n rows. All must be real, finite and use identical row order.
    """
    raw=tuple(map(np.asarray,(core,left,right)))
    if any(np.iscomplexobj(a) for a in raw): raise TypeError('real arrays required')
    C,X,Y=(np.asarray(a,dtype=np.float64) for a in raw)
    if any(a.ndim!=2 or not np.all(np.isfinite(a)) for a in (C,X,Y)):
        raise ValueError('finite matrices required')
    n,c=C.shape
    a,b=X.shape[1],Y.shape[1]
    if a*b==0 or X.shape[0]!=n or Y.shape[0]!=n:raise ValueError('row count or active spaces')
    if mode=='particle':
        if c+2!=n: raise ValueError('particle requires n-2 core columns')
        log,sign,Q=_complement(C)
        P=X.T@Q
        R=Y.T@Q
        factor=sign
    elif mode=='hole':
        if c+a+b!=n+2: raise ValueError('hole requires n+2 total columns')
        log,sign,Q=_complement(np.column_stack([C,X,Y]).T)
        P=Q[c:c+a];R=Q[c+a:]
        i=np.arange(c,c+a)[:,None]
        j=np.arange(c+a,c+a+b)[None,:]
        factor=sign*(1-2*((1+i+j)%2))
    else: raise ValueError('mode must be particle or hole')
    return log,factor*(np.outer(P[:,0],R[:,1])-np.outer(P[:,1],R[:,0]))

def signed_logpsi(core,left,right,coeff,mode='particle'):
    """Coherent signed sum. Add any common Jastrow to the returned log magnitude."""
    log,L=table(core,left,right,mode)
    if np.iscomplexobj(coeff) or np.shape(coeff)!=L.shape or not np.all(np.isfinite(coeff)):
        raise ValueError('finite real coefficient matrix must match active dimensions')
    y=np.sum(L*coeff)
    return (np.sign(y),log+np.log(abs(y))) if y!=0. else (0.,-np.inf)

def particle_ratios(inverse,left,right):
    """Optional faster ratios when a stable inverse for [core,X0,Y0] already exists.
    Not safe at a singular or ill-conditioned pivot. Use table() there instead.
    """
    P=left.T@inverse[-2:,:].T;R=right.T@inverse[-2:,:].T
    return np.outer(P[:,0],R[:,1])-np.outer(P[:,1],R[:,0])
