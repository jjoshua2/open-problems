import numpy as np,export,heg,time,ctypes
from heg import *
lib.drift.restype=D
F='runs/f130_50.npz'; export.PICK.update({'85':list(range(10))})
for n,rs in (((65,65),50.),((85,51),50.),((65,0),50.),((113,113),50.)):
    g=export.gas(n,rs); th=heg.transfer(g,F); th=th+0; g.set(th); X=g.uniform(32,1); lp=np.zeros(32); lib.logs(32,P(X),P(lp)); ref=g.measure(X)['lp']; X=g.start(64,1); la=np.zeros(64); a=np.zeros(64)
    out=[]
    for mode,st in ((0,.04),(1,1.)): t=time.time(); lib.metro(64,P(X),P(la),40,D(st*rs),mode,ctypes.c_uint64(1),P(a)); out+=[round((time.time()-t)/64/40*1e3,3),round(a.mean(),2)]
    print(n,'value-core',abs(lp-ref).max(),'drift 300',lib.drift(P(X),300,D(.5*rs),ctypes.c_uint64(3)),'ms,acc',out,'after metro',abs(la-g.measure(X)['lp']).max(),flush=True)
