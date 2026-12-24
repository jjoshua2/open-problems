import sys, time, resource
sys.path.insert(0, "/workspace/c01_58_90")
import numpy as np, jax, jax.numpy as jnp
from common import *
n=90
la, cell, ew, fn, params = baseline(n)
L=float(cell.A[0,0])
lv=jax.jit(jax.vmap(lambda x: la(x)[0]))
S=np.load('walk90_all_base/samples.npz'); X0=S['X'][-1]
rng=np.random.default_rng(2)
def run(X, lp, kind, step, ns, k=1):
    acc=0; t=time.time()
    for s in range(ns):
        if kind=='all':
            prop=(X+rng.normal(0,step,X.shape))%L
        else:
            prop=X.copy()
            for c in range(len(X)):
                idx=rng.choice(n,k,replace=False)
                for i in idx: prop[c,2*i:2*i+2]=(prop[c,2*i:2*i+2]+rng.normal(0,step,2))%L
        l1=np.asarray(lv(jnp.asarray(prop)))
        a=np.log(rng.uniform(size=len(X)))<2*(l1-lp)
        X=X.copy(); X[a]=prop[a]; lp=lp.copy(); lp[a]=l1[a]; acc+=a.sum()
    return X, lp, acc/(ns*len(X)), time.time()-t
lp0=np.asarray(lv(jnp.asarray(X0)))
for step in (0.6,1.2,2.0,3.0):
    X,lp,a,dt=run(X0.copy(),lp0.copy(),'all',step,15)
    print('all step',step,'acc',round(a,3),'lp',round(lp.mean(),1),'max',round(lp.max(),1),'sec',round(dt),flush=True)
for k,step in ((1,8),(1,15),(3,8),(5,6),(10,4)):
    X,lp,a,dt=run(X0.copy(),lp0.copy(),'k',step,15,k)
    print('k',k,'step',step,'acc',round(a,3),'lp',round(lp.mean(),1),'sec',round(dt),flush=True)
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
