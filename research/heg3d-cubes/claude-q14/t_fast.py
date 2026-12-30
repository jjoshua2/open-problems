import numpy as np,heg,ctypes,time,sys,export
from heg import *
l2=ctypes.CDLL('/home/claude/q14/libsjb2.so')
for f,n,rs in (('runs/b114_10.npz',114,10.),('runs/b246_10.npz',246,10.)):
    g,th,z=export.load(f,n,rs); g.set(th); old=heg.lib; res=[]
    X0=z['X'][:8].copy(); W=8
    for L,name in ((old,'old'),(l2,'new')):
        heg.lib=L; L.grad1.restype=D; g2=heg.Gas(n,rs); g2.noslope(); g2.set(th)
        for mode,st in ((0,.035*rs),(1,.6*rs)):
            X=X0.copy(); la=np.zeros(W); a=np.zeros(W); t=time.time(); L.metro(W,P(X),P(la),60,D(st),mode,ctypes.c_uint64(5),P(a)); t=time.time()-t; res.append((name,mode,X,la)); print(n,name,mode,'us per move',t/60/W*1e6,a.mean())
        heg.lib=old
    for m in (0,1): print('same chain: dx',abs(res[m][2]-res[2+m][2]).max(),'dlp',abs(res[m][3]-res[2+m][3]).max())
