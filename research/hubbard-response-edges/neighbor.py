"""Additional exact local actions on previously stored draws."""
from sampler import State,load,ptr
import ctypes as ct
import numpy as np
from direct_stats import parts,combine
from motif import child
from pathlib import Path
import sys,time

class Neighbors(State):
    core=ct.CDLL('./neighbor_core.so').neighbor_values
    core.restype=None

    def edges(self,X,o,w,full=True):
        # Normalize by the parent translation sum. The array order follows legal
        # hops of X, even when Fast operates on translated occupations.
        h=combine(o,w)
        v=w*o[...,1]*np.exp(o[...,0]-h[0][:,None])*h[1][:,None]
        np.testing.assert_allclose(v.sum(-1),1.,atol=1e-9)
        z=np.zeros((len(X),8*self.L+1,2))
        for j in range(len(w)):
            p=np.zeros_like(z)
            self.core(*self.args,len(X),ptr(X),j,int(full),ptr(p))
            if not np.isfinite(p).all():raise ArithmeticError('component failed')
            assert abs(p[:,0,1]-o[:,j,0]).max()<1.e-7
            p[:,0,1]=1.
            z+=p*v[:,j,None,None]
        if full:
            error=abs(8*(X==3).mean(-1)-z[:,1:,1].sum(-1)/self.L-h[2])
            assert np.max(error)<1e-7,error.max()
        return z

def sample(ly,tag):
    if tag in ('direct','thin'):
        d=parts(ly)
        if tag=='thin':
            assert ly==32
            return dict(X=d['X'][::8],x=d['x'][::8],w=d['w'])
        return {s:d[s] for s in ['X','x','y','rows','m','w']}
    assert tag in ('bridge','rep')
    xs=[]
    for i in range(4):
        with np.load(f'{tag}{ly}_part{i}.npz') as f:xs.append([f[s] for s in ['X','x','y','rows','m']])
    d={k:np.concatenate(a) for k,a in zip(['X','x','y','rows','m'],zip(*xs))}
    d['w']=np.ones(8) if ly==16 else np.array([1.,2**.5,1.])
    return d

def work(ly,tag,full,limit=None):
    timer=time.perf_counter()
    st=Neighbors(load(ly))
    d=sample(ly,tag)
    w=d['w']
    X=d['X'];x=d['x']
    if not full:
        X=np.concatenate([X,child(X,d['rows'],d['m'])])
        x=np.concatenate([x,d['y']])
    X=np.ascontiguousarray(X.reshape(-1,st.L),np.int8)
    x=x.reshape(len(X),*x.shape[-2:])[:,:len(w),:]
    if limit is not None:X=X[:limit];x=x[:limit]
    base='all' if full else 'bare'
    path=Path(f'neighbor_{ly}_{tag}_{base}')
    if limit is None:path.mkdir(exist_ok=True)
    print(path,len(X),flush=True)
    for i in range(0,len(X),128):
        file=path/f'{i}.npz'
        ids=slice(i,i+128)
        if file.exists() and limit is None:
            with np.load(file) as f:assert np.array_equal(X[ids],f['X'])
            continue
        v,idx=np.unique(X[ids],axis=0,return_index=True)
        z=st.edges(v,x[ids][idx],w,full)
        _,r=np.unique(X[ids],axis=0,return_inverse=True)
        if full:out=z[r.ravel()]
        else:out=np.stack([z[:,0,0],z[:,0,0]*8*(v==3).mean(-1)-z[:,1:,0].sum(-1)/st.L],-1)[r.ravel()]
        if limit is None:
            tmp=file.with_suffix('.tmp.npz')
            np.savez(tmp,X=X[ids],z=out)
            tmp.replace(file)
        if i%512==0 or i+128>=len(X):print(i,len(v),out.shape,round(time.perf_counter()-timer,2),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    work(int(sys.argv[1]),sys.argv[2],sys.argv[3]=='full',int(sys.argv[4]) if len(sys.argv)>4 else None)
