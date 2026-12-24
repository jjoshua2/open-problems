import ctypes,os,numpy as np,pbf,loc,fast,lfit,hubbf as H
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),"libjoint.so")); C,D,P=ctypes.c_int,ctypes.c_double,H.P
TIE=dict(gate=True,tieB="uniform",tieH="stripe",tieT="stripe",tieJ="uniform",orbr=6)
def grad(st,R,coef,c0,conf,cls,sc):
    """O (n x anchor parameters), raw features f, a = c0 + c.f, log|psi|"""
    conf=np.ascontiguousarray(conf,np.int8); n=len(conf); nP=cls["n"]; O=np.zeros((n,nP),np.float32); F=np.zeros((n,R.P),np.float32); l=np.zeros(n); a=np.zeros(n); p=st.pars(); b=np.ascontiguousarray(R.b[0],np.float64); coef=np.ascontiguousarray(coef,np.float64)
    bad=lib.jgrad(ctypes.byref(p),ctypes.byref(R.p),P(b),P(coef),D(c0),C(n),P(conf),P(l),P(a),C(nP),*[P(cls[k]) for k in ("B","h0","h","O","sO","t0","t","e0","e","sE","J")],P(sc),P(O),P(F)); return O,F,a,l,bad
def updated(st,cls,d):
    """pbf's update without the re-orthogonalisation changing b Phi: the determinant only changes by a factor"""
    return st.updated(cls,d)
