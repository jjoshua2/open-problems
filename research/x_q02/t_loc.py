import numpy as np, time, sys
sys.path.insert(0,'.')
from engine import *
rng=np.random.default_rng(2)
x=rng.uniform(0,L,(3,42))
for w in ('pr52','star'):
    s=State(w)
    t=time.time(); a=s.local(x); print(w,'time',time.time()-t)
    b=s.local(x,h=3e-4)
    print(a['eloc'], b['eloc']-a['eloc'], a['kgrad'], a['logpsi'])
