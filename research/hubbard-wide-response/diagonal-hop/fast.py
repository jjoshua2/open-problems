import ctypes,os,numpy as np,pbf,loc,hubbf as H
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),"libfast.so")); C,D,P=ctypes.c_int,ctypes.c_double,H.P
class Resp(loc.Resp):
    """loc.Resp with the fast ratios; one filter, double precision"""
    def __init__(s,*a,**k): super().__init__(*a,**k); pbf.set_t2(lib,a[0].geo); assert len(s.taus)==1; s.gf,s.bPf=s.g.astype(np.float64),s.bPhi.astype(np.float64); s.p.gf,s.p.bPf=s.gf.ctypes.data,s.bPf.ctypes.data
    def run(s,coef,c0,conf,rng,burn=0,ns=1,thin=1,pex=0.3,eloc=True,every=150):
        nc,L=conf.shape; oc=np.empty((ns,nc,L),np.int8); oe=np.zeros((ns,nc)) if eloc else None; ol=np.empty((ns,nc)); info=np.zeros(2); coef=np.ascontiguousarray(coef,np.float64); lib.frun(ctypes.byref(s.p),P(coef),D(c0),C(nc),P(conf),P(rng),C(burn),C(ns),C(thin),D(pex),C(every),P(oc),P(oe),P(ol),P(info)); return oc,oe,ol,info
    def feat(s,conf):
        conf=np.ascontiguousarray(conf,np.int8); n=len(conf); f=np.empty((n,s.P),np.float32); h=np.empty((n,s.P),np.float32); e=np.zeros(n); z=np.zeros(s.P); lib.ffeat(ctypes.byref(s.p),P(z),C(n),P(conf),P(f),P(h),P(e)); return f,h,e
