"""Spins at fixed positions: free-electron (Slater) conditional sampling by up-down swaps, any cell with plane waves."""
import numpy as np, itertools, numba as nb
def kset(C,m,twist=None):
    """m lowest plane waves -> real closed-shell orbitals list (k vectors, half set)"""
    d=len(C);G=2*np.pi*np.linalg.inv(C).T
    v=np.array(list(itertools.product(range(-7,8),repeat=d))); k=v@G; k2=(k**2).sum(1); o=np.argsort(k2,kind='stable'); v=v[o];k=k[o];k2=k2[o]
    assert k2[m]-k2[m-1]>1e-9,'open shell'
    pos=np.array([tuple(a)>(0,)*d for a in v[:m]]); return k[:m][pos]
def orb(x,k):
    p=x@k.T; return np.concatenate([np.ones(x.shape[:-1]+(1,)),np.cos(p)*np.sqrt(2),np.sin(p)*np.sqrt(2)],-1)
@nb.njit(cache=True)
def resample(P,s,nsw,alpha,seed):
    """P: (n,m) orbitals at every position, s: +-1 spins. Metropolis on |DuDd|^(2 alpha) by swaps. returns spins"""
    np.random.seed(seed);n,m=P.shape
    u=np.empty(m,np.int64);d=np.empty(m,np.int64);a=0;b=0
    for i in range(n):
        if s[i]>0: u[a]=i;a+=1
        else: d[b]=i;b+=1
    Au=np.linalg.inv(P[u]);Ad=np.linalg.inv(P[d]);acc=0
    for t in range(nsw):
        i=np.random.randint(m);j=np.random.randint(m)
        ru=0.;rd=0.
        for k in range(m): ru+=P[d[j],k]*Au[k,i]; rd+=P[u[i],k]*Ad[k,j]
        if np.log(np.random.random())<2*alpha*np.log(abs(ru*rd)+1e-300):
            pu=u[i];pd=d[j]
            for A,row,c,r in ((Au,P[pd],i,ru),(Ad,P[pu],j,rd)):
                w=np.zeros(m)
                for l in range(m):
                    for k in range(m): w[l]+=row[k]*A[k,l]
                w[c]-=1.
                col=A[:,c].copy()/r
                for k in range(m):
                    for l in range(m): A[k,l]-=col[k]*w[l]
            u[i]=pd;d[j]=pu;acc+=1
            if acc%200==0: Au=np.linalg.inv(P[u]);Ad=np.linalg.inv(P[d])
    o=np.empty(n)
    for k in range(m): o[u[k]]=1.;o[d[k]]=-1.
    return o,acc/nsw
def allswaps(P,m):
    """log|ratio|^2 for all up i, down j swaps; P (n,m), up first"""
    Au=np.linalg.inv(P[:m]);Ad=np.linalg.inv(P[m:]); U=P[m:]@Au; D=P[:m]@Ad  # U[j,i], D[i,j]
    return 2*np.log(np.abs(U.T*D)+1e-300)
def gvec(C,qmax):
    d=len(C);G=2*np.pi*np.linalg.inv(C).T;M=int(qmax/np.linalg.svd(G)[1].min())+1
    v=np.array(list(itertools.product(range(-M,M+1),repeat=d)));q=v@G;k=np.linalg.norm(q,axis=1)
    keep=(k<qmax)&np.array([tuple(a)>(0,)*d for a in v]);o=np.argsort(k[keep],kind='stable');return q[keep][o]
def sk(x,s,q):
    """per-config S(q): s None -> charge"""
    out=np.empty((len(x),len(q)))
    for a in range(0,len(x),256):
        p=np.exp(1j*(x[a:a+256]@q.T)); r=(p if s is None else p*s[a:a+256,:,None]).sum(1); out[a:a+256]=abs(r)**2/x.shape[1]
    return out
def shells(q):
    k=np.round(np.linalg.norm(q,axis=1),6);u=np.unique(k);return u,[k==a for a in u]
