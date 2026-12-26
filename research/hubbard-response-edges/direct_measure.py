"""Rebuild component energies on direct samples and one neighbor per draw group."""
import numpy as np
from pathlib import Path
import sys,time
from direct_draw import weights
from edges import hop
from sampler import State,load

def evaluate(st,X,w,label):
    # Rejected proposals repeat an input. Evaluate once but keep each draw with multiplicity.
    x,i=np.unique(X.reshape(-1,st.L),return_inverse=True,axis=0)
    print(label,'unique',len(x),'of',i.size,flush=True)
    result=[]
    for j in range(len(w)):
        t=time.perf_counter()
        q=st.shift(x,j,True)
        print(label,j,round(time.perf_counter()-t,3),flush=True)
        result.append(q[i.reshape(-1)].reshape(*X.shape[:-1],3))
    return np.stack(result,-2)

def measure(ly):
    if not __debug__:raise RuntimeError('Assertions required')
    f=np.load(f'direct{ly}_draws.npz')
    st=State(load(ly));seed=int(f['seed']);w=weights(ly)
    assert np.array_equal(w,f['w'])
    X=f['X'];stride=8 if ly==32 else 2
    rows=np.arange(0,len(X),stride)[:,None]+np.random.default_rng(seed+20000).integers(stride,size=(len(X)//stride,X.shape[1]))
    y,m=hop(X[rows,np.arange(X.shape[1])],st.d['nn'],seed+10000)
    start=time.perf_counter()
    blocks=4 if ly==32 else 2
    h=len(X)//blocks
    for k in range(blocks):
        fn=Path(f'direct{ly}_part{k}.npz')
        if fn.exists():raise FileExistsError(fn)
        a=slice(k*h,(k+1)*h);b=slice(k*h//stride,(k+1)*h//stride)
        u=X[a]
        z=evaluate(st,np.concatenate([u,y[b]],0),w,str(k))
        x=z[:h];target=f['o'][a]
        err=abs(x[...,0]-target[...,0]).max()
        assert err<1.e-7 and np.array_equal(x[...,1],target[...,1])
        meta={key:f[key] for key in ('warmup','initial_err','diag','accept','phase')} if k==0 else {}
        np.savez_compressed(fn,X=u,x=x,y=z[h:],rows=rows[b],m=m[b],w=w,seed=seed,stride=stride,err=err,**meta)
        print('part',k,'elapsed',round(time.perf_counter()-start,2),'max log discrepancy',err,flush=True)
if __name__=='__main__':measure(int(sys.argv[1]))
