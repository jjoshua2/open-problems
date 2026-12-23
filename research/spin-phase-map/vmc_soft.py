"""Soft-mode analysis of projected pair states (psi = det f) by Monte Carlo."""
import ctypes, os, numpy as np
from numpy.ctypeslib import ndpointer as nd
_l=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libsoft.so')); I=ctypes.c_int; ip=nd(np.int32,flags='C'); dp=nd(float,flags='C')
_l.soft.argtypes=[I,I,ip,ip,dp,dp,I,ctypes.c_long,I,I,I,ip,dp,dp,dp]; _l.soft_local.argtypes=[I,I,ip,ip,dp,dp,I,ip,dp,dp,dp]
def sample(N,bi,bj,J,f,chains=16,count=500,thin=2,burn=200,seed=1,x=None,second=False):
    """-> x, G0, G1 (chains, K, K) means over each chain's samples, K = 1 + nb + N"""
    nb=len(bi); K=1+nb+N
    if x is None: r=np.random.default_rng(seed); x=np.array([r.permutation(np.repeat([1,-1],N//2)) for _ in range(chains)],np.int32)
    G0=np.empty((chains,K,K)); G1=np.empty((chains,K,K)); G2=np.empty((chains,K,K))
    _l.soft(N,nb,np.ascontiguousarray(bi,np.int32),np.ascontiguousarray(bj,np.int32),np.ascontiguousarray(J,float),np.ascontiguousarray(f,float),chains,seed,burn,count,thin,x,G0,G1,G2)
    return (x,G0/count,G1/count,G2/count) if second else (x,G0/count,G1/count)
def local(N,bi,bj,J,f,x):
    n=len(x); nb=len(bi); K=1+nb+N; lg=np.empty(n); U=np.empty((n,K)); H=np.empty((n,K))
    _l.soft_local(N,nb,np.ascontiguousarray(bi,np.int32),np.ascontiguousarray(bj,np.int32),np.ascontiguousarray(J,float),np.ascontiguousarray(f,float),n,np.ascontiguousarray(x,np.int32),lg,U,H); return lg,U,H
def channels(G0,G1,nb):
    """Centered matrices: singlet (bond operators, constant projected out) and triplet (Sz)."""
    q=slice(1,1+nb); s=slice(1+nb,None); E=G1[0,0]; m=G0[0,q]
    S0=G0[q,q]-np.outer(m,m); h=(G1[q,q]+G1[q,q].T)/2; e=(G1[0,q]+G1[q,0])/2     # <1|H|q>, <q|H|1>
    S1=h-np.outer(m,e)-np.outer(e,m)+E*np.outer(m,m)-E*S0
    return E,m,S0,S1,G0[s,s],(G1[s,s]+G1[s,s].T)/2-E*G0[s,s]

def spread(G0,G1,G2,nb,ch,v):
    """cost and spread of one pattern v (over bonds for 'S', sites for 'T'); also the state's own energy variance"""
    E=G1[0,0]; V0=G2[0,0]-E*E; K=len(G0)
    if ch=='S': c=np.zeros(K,complex); c[1:1+nb]=v; c[0]=-(G0[0,1:1+nb]@v)
    else: c=np.zeros(K,complex); c[1+nb:]=v
    q=lambda M:(c.conj()@M@c).real; n=q(G0); e=q(G1)/n; return e-E, np.sqrt(max(q(G2)/n-e*e,0)), V0

_l.dressed.argtypes=[I,I,ip,ip,dp,dp,dp,I,ip,dp]
def dressed(N,bi,bj,J,f,tw,x):
    R=np.empty((len(x),len(bi))); _l.dressed(N,len(bi),np.ascontiguousarray(bi,np.int32),np.ascontiguousarray(bj,np.int32),np.ascontiguousarray(J,float),np.ascontiguousarray(f,float),tw,len(x),np.ascontiguousarray(x,np.int32),R); return R
