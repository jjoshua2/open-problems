import numpy as np,heg,time,ctypes,os
from heg import *
os.environ['OMP_NUM_THREADS']='1'
for n in (114,162,246):
    g=heg.Gas(n,10.); th=np.zeros(g.B.shape[1]); th[g.lab=='T']=1e-9; th[g.lab=='pc']=-1e-9; g.set(th); X=g.start(1,1); la=np.zeros(1); a=np.zeros(1); t=time.time(); lib.metro(1,P(X),P(la),200,D(.01),0,ctypes.c_uint64(1),P(a)); t1=time.time()-t; t=time.time(); [g.grad(X[0]) for _ in range(100)]; print(n,'logpsi us',t1/200*1e6,'grad us',(time.time()-t)/100*1e6)
