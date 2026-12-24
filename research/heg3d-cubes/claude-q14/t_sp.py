import numpy as np,heg,time,os
for n in (114,162,246):
    g=heg.Gas(n,10.); th=np.zeros(g.B.shape[1]); th[g.lab=='T']=1e-9; g.set(th); X=g.start(8,1); t=time.time(); [g.grad(X[k%8]) for k in range(200)]; print(n,'1 core grad us',(time.time()-t)/200*1e6, end=' ')
    X=g.start(16,1); t=time.time(); g.measure(X); print('measure 4 threads ms/cfg',(time.time()-t)/16*1e3)
