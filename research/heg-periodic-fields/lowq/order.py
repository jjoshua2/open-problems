"""Low-wavevector structure, variance and disconnected-bond controls in 64 and 128."""
from exchange_cov import *
from cells import a
from start import cache,bank
import ctypes as ct
from scipy.signal import fftconvolve
lib=ct.CDLL('./lowq/bonds.so')
lib.moments.argtypes=[ct.c_int]*4+[ct.c_void_p]*5;lib.moments.restype=None
def basis(n):
    B=fc.B if n==128 else 2*np.pi*np.linalg.inv((8*a).T)
    g,q,v=fc.modes(B);v=v*128/n
    J=np.flatnonzero(q<3);h=g[J];k=max(abs(h).ravel())
    W=np.zeros((2*k+1,2*k+1),complex)
    for t in [h,-h]:W[tuple((k+t).T)]=v[J]/n
    P=fftconvolve(W,W.conj(),mode='full').real
    assert abs(P[2*k,2*k]-2*(abs(v[J])**2).sum()/n**2)<1.e-11
    hh=np.zeros(len(g));ix=q<6.00000001
    hh[ix]=P[tuple((g[ix]+2*k).T)]
    return B,g,q,v,np.c_[v.real*(q<3),v.imag*(q<3),hh],P[2*k,2*k]
def check(x,S,C,Z,n,B,g,q,v):
    h=np.where(np.arange(n)<n//2,1,-1)
    u=np.exp(1j*(x@B.T)@g.T)
    assert abs(C-abs(u.sum(0))**2/n).max()<1e-9 and abs(S-abs(h@u)**2/n).max()<1.e-9
    U=u[:,q<3];V=v[q<3];M=((U*V)@U.conj().T+(U.conj()*V)@U.T)/n
    M*=h[:,None]*h[None];np.fill_diagonal(M,0.)
    assert abs((S[q<3]-1)@V-M.sum()*.5)<1e-9
    a=abs(M.sum(1))**2;b=(abs(M)**2).sum()/2
    e=np.max(abs(Z-np.array([a.sum(),b])))
    assert e<1.e-9,e
    return e
def extract(key,n):
    B,g,q,v,W,p0=basis(n)
    Y=bank(key);sh=Y.shape[:2];x=Y[:,:,7:].reshape(-1,n,2)
    X=np.ascontiguousarray(x@B.T);m=len(x);l=len(g);lim=int(abs(g).max());assert lim<=40
    out=np.empty((m,l,2));t=np.empty((m,2))
    lib.moments(m,n,l,lim,*[b.ctypes.data for b in (g,X,W,out,t)])
    t[:,1]+=n*(n-1)*.5*p0;S=out[:,:,0];C=out[:,:,1]
    e=check(x[0],S[0],C[0],t[0],n,B,g,q,v)
    bs=fc.basis(q,v);S2=(S-1)@bs;C2=(C-1)@bs
    k0=np.min(q);pk=np.sqrt(8*np.pi/np.sqrt(3))
    bands=[abs(q-k0)<1e-7, q<1,(q>=1)&(q<2),(q>=2)&(q<3),abs(q-pk)<1e-7]
    B0=np.stack([b/b.sum() for b in bands],axis=1)
    L=S2[:,:5].sum(1);Lc=C2[:,:5].sum(1)
    D=abs(L)**2-t[:,0]+t[:,1]
    def r(a):return a.reshape(*sh,*a.shape[1:])
    def low(z):return r(z[:,:5].sum(1))
    def mean(z):return r(z).mean(1)
    # Keep only per-chain statistics, except for the scalar time series and the 8 bins.
    path=cache/('omega'+key+'.npz')
    np.savez(path,S=mean(S),C=mean(C),sb=r(S@B0),cb=r(C@B0),spin=r(S2),charge=r(C2),
             dis=r(D),check=e,abs2=r(abs(L)**2),selfterm=r(t[:,0]),pairterm=r(t[:,1]))
    print(key,'check',e,flush=True)
if __name__=='__main__':
    import sys
    for tag in sys.argv[1:]:extract(tag,64 if tag.startswith('fF') else 128)
