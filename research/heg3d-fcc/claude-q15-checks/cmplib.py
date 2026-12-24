# same moves with the published kernel (libsjb.so) and the one with the faster determinant (libsjb_lu.so)
import sys,numpy as np,export,ctypes,heg,os
lib,P,D=heg.lib,heg.P,heg.D
o=[]
for c,n,rs in (('137p',(137,0),30),('137p',(137,0),100),('178',(89,89),60),('178',(89,89),100)):
    g,th,z=export.load(f'runs/h{c}_{rs}.npz',n,float(rs)); g.set(th)
    X=np.concatenate([z['X'][:64],g.uniform(64,3)]).copy(); W=len(X)
    for mode,k in ((0,20),(1,150)):
        la=np.zeros(W); a=np.zeros(W); lib.metro(W,P(X),P(la),k,D(.02*rs if mode==0 else .5*rs),mode,ctypes.c_uint64(9),P(a)); o+=[la.copy(),X.ravel().copy()]
np.savez(sys.argv[1],*o)
