import ctypes,os,numpy as np,fast,hubbf as H
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),"libsym.so")); C,D,P=ctypes.c_int,ctypes.c_double,H.P
def shifts(g):
    """images of the sites under the shifts by 0 .. lam-1 along the stripe direction (a shift by lam only flips the spins)"""
    x,y=g.lat.x,g.lat.y; return np.ascontiguousarray([x*g.ly+(y+b)%g.ly for b in range(g.lam)],np.int32)
class Resp(fast.Resp):
    """fast.Resp with the sum over shifts; run also gives the weights of the shifts"""
    def __init__(s,st,*a,weights=None,**k):
        super().__init__(st,*a,**k); s.map=shifts(st.geo); w=np.ones(16)
        if weights is not None: s.map=s.map[:len(weights)].copy(); w[:len(weights)]=weights
        lib.sweights(C(16),P(w))
    def srun(s,coef,c0,conf,rng,burn=0,ns=1,thin=1,pex=0.3,eloc=True,every=150):
        nc,L=conf.shape; nb=len(s.map); oc=np.empty((ns,nc,L),np.int8); oe=np.zeros((ns,nc)) if eloc else None; ol=np.empty((ns,nc)); ow=np.empty((ns,nc,nb)); info=np.zeros(2); coef=np.ascontiguousarray(coef,np.float64); lib.srun(ctypes.byref(s.p),P(coef),D(c0),C(nb),P(s.map),C(nc),P(conf),P(rng),C(burn),C(ns),C(thin),D(pex),C(every),P(oc),P(oe),P(ol),P(ow),P(info)); return oc,oe,ol,ow,info
