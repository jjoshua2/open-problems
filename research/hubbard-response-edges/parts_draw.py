"""Recreate the channels from the published measurements. No new sampling."""
import ctypes as ct
from pathlib import Path
import numpy as np
from motif import child
import sys,time

def source(n,tag):
    parts=[]
    for i in range(4):
        with np.load(f'{tag}{n}_part{i}.npz') as f:
            parts.append([f[s] for s in ('X','x','y','rows','m')])
    X,x,y,r,m=[np.concatenate(a) for a in zip(*parts)]
    Y=child(X,r,m)
    return np.concatenate([X,Y]),np.concatenate([x,y]),r,m

def evaluate(n,tag):
    from sampler import State,load,ptr
    core=ct.CDLL('./parts.so').parts
    core.restype=None
    st=State(load(n))
    X,O,r,m=source(n,tag)
    X=np.ascontiguousarray(X.reshape(-1,6*n),np.int8)
    o=O.reshape(-1,8,4)
    u,i,j=np.unique(X,axis=0,return_index=True,return_inverse=True)
    q=u.reshape(-1,6,n)
    out=np.zeros((*o.shape[:2],13))
    start=time.perf_counter()
    for k in range(8):
        z=np.ascontiguousarray(np.roll(q,k,-1),np.int8)
        t=np.empty((len(u),16))
        core(*st.args,len(u),ptr(z),ptr(t))
        assert np.isfinite(t).all() and np.all(t[:,0]>-1.e299) and np.all(abs(t[:,1])==1)
        phase=np.zeros(len(u),int)
        if k:
            for spin in (1,2):
                f=np.count_nonzero(q[...,-k:]&spin,axis=2)
                b=np.count_nonzero(q[...,:-k]&spin,axis=2)
                phase+=(f*b).sum(-1)
        response=t[:,2:].sum(-1)
        err=np.max(np.abs(t[:,0]+np.log(abs(response))-o[i,k,0]))
        rb=np.max(np.abs(1/response-o[i,k,3])/(1+abs(o[i,k,3])))
        assert err<1.e-7 and rb<1.e-7
        assert np.all(t[:,1]*(1-2*(phase%2))*np.sign(response)==o[i,k,1])
        out[:,k]=t[j.reshape(-1),3:]
        print(n,tag,k,len(u),'log and ratio error',err,rb,'elapsed',round(time.perf_counter()-start,2),flush=True)
    out=out.reshape(*O.shape[:-1],13)
    mismatch=np.max(abs((out.sum(-1)+float(st.d['c0']))*O[...,3]-1.))
    print(n,tag,'all component reconstructions',out[...,0].size,'worst',mismatch,flush=True)
    assert mismatch<1.e-7
    path=Path(f'parts_{tag}{n}.npz')
    tmp=path.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,F=out,c0=st.d['c0'])
    tmp.replace(path)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    for key in sys.argv[1:]:
        evaluate(int(key[-2:]),key[:-2])
