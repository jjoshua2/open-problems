import cell128 as c
from cell128 import *
import time
for name in ['PM','stripe']:
  for j in [0,1]:
    m=Cell128(name,32,j); t=time.time()
    y=m.draw(m.p,4242+j,6,60,800,6)
    print(name,j,np.round(desc(y)['E'],2),'acc',round(y[:,:,6].mean(),3),'sec',round(time.time()-t,1),flush=True)
