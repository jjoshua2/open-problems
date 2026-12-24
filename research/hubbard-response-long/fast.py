import ctypes,os,numpy as np,loc,hubbf as H
D_=os.path.dirname(os.path.abspath(__file__)); lib=ctypes.CDLL(os.path.join(D_,"libf2double.so")); lib32=ctypes.CDLL(os.path.join(D_,"libf2float.so")); C,D,P=ctypes.c_int,ctypes.c_double,H.P
class Resp(loc.Resp):
    """loc.Resp with the fast ratios; one filter, double precision. run32: chains in double, local energies in single precision, checked in double where they stand out"""
    def __init__(s,*a,**k): super().__init__(*a,**k); assert len(s.taus)==1; s.gf,s.bPf=s.g.astype(np.float64),s.bPhi.astype(np.float64); s.p.gf,s.p.bPf=s.gf.ctypes.data,s.bPf.ctypes.data
    def run(s,coef,c0,conf,rng,burn=0,ns=1,thin=1,pex=0.3,eloc=True,every=150,lib_=None):
        nc,L=conf.shape; oc=np.empty((ns,nc,L),np.int8); oe=np.zeros((ns,nc)) if eloc else None; ol=np.empty((ns,nc)); info=np.zeros(2); coef=np.ascontiguousarray(coef,np.float64); (lib_ or lib).frun(ctypes.byref(s.p),P(coef),D(c0),C(nc),P(conf),P(rng),C(burn),C(ns),C(thin),D(pex),C(every),P(oc),P(oe),P(ol),P(info)); return oc,oe,ol,info
    def energy(s,coef,c0,x,lib_=None): return s.run(coef,c0,np.ascontiguousarray(x,np.int8).copy(),H.seeds(len(x),1),ns=1,thin=0,lib_=lib_)[1][0]
    def run32(s,coef,c0,conf,rng,ns=1,thin=1):
        oc,_,ol,info=s.run(coef,c0,conf,rng,ns=ns,thin=thin,eloc=False); X=oc.reshape(-1,oc.shape[2]); e=s.energy(coef,c0,X,lib32); m=np.median(e); z=1.4826*np.median(abs(e-m)); q=np.flatnonzero(~(abs(e-m)<4*z)); 
        if len(q): e2=s.energy(coef,c0,X[q]); s.worst=(len(q),abs(e2-e[q]).max()); e[q]=e2
        return oc,e.reshape(oc.shape[:2]),ol,info
