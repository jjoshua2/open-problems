"""Extract base/response component amplitude ratios for a cheap nonlinear correction."""
import numpy as np
from sampler import State,load
from cache_audit import inputs
from pathlib import Path
import sys

def base(ly):
    d=load(ly)
    return State(dict(d,coef=np.zeros_like(d['coef']),c0=np.array(1.)))

def ratios(st,X,o):
    # At inference, the same inverse factor is available from 1/(c0 + cs).
    # Here rebuild the base independently, including the determinant sign.
    shape=X.shape[:-1]
    v,inds=np.unique(X.reshape(-1,st.L),axis=0,return_inverse=True)
    B=np.stack([st.shift(v,b,False) for b in range(o.shape[-2])],1)
    B=B[inds.reshape(-1)].reshape(*shape,o.shape[-2],3)
    t=np.exp(B[...,0]-o[...,0])*B[...,1]*o[...,1]
    assert np.isfinite(t).all()
    return t

def archived(ly):
    st=base(ly)
    res={}
    for seed in (735,791,933,1619 if ly==16 else 1613):
        (X,x),(Y,y)=inputs(ly,seed)
        t=ratios(st,np.vstack([X,Y]),np.vstack([x,y]))
        print('archive',ly,seed,np.quantile(t[...,0],[0,.1,.5,.9,1]),flush=True)
        res[str(seed)]=t
    np.savez_compressed(f'inverse_fit{ly}',**res)

def direct(ly):
    st=base(ly)
    for k in range(2 if ly==16 else 4):
        name=f'inverse{ly}_part{k}.npz'
        if Path(name).exists():continue
        with np.load(f'direct{ly}_part{k}.npz') as z:
            X=z['X'];m=z['m'];rows=z['rows']-k*len(X)
            Y=X[rows,np.arange(X.shape[1])].copy()
            for h in (2,3): Y[(*np.indices(rows.shape),m[...,h])]^=m[...,4].astype(np.int8)
            v=ratios(st,np.vstack([X,Y]),np.vstack([z['x'],z['y']]))
            np.savez_compressed(name,x=v[:len(X)],y=v[len(X):])
            print('direct',ly,k,v.shape,flush=True)

if __name__=='__main__':
    {'archived':archived,'direct':direct}[sys.argv[1]](int(sys.argv[2]))
