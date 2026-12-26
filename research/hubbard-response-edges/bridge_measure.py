"""Complete all component energies and ratios. Resume only intact parts from the same draw."""
from pathlib import Path
import numpy as np
import ctypes as ct
import time,sys
from sampler import State,load,ptr
from edges import hop

class Bridge(State):
    core=ct.CDLL('./bridge.so').bridge_values
    core.restype=None
    def val(self,x,energy=True):
        x=np.ascontiguousarray(x,np.int8)
        assert x.shape[-1]==self.L and energy
        for spin in [1,2]:
            assert np.all(np.count_nonzero(x&spin,axis=-1)==self.N//2)
        o=np.empty((*x.shape[:-1],4))
        self.core(*self.args,o.size//4,ptr(x),ptr(o))
        if not np.isfinite(o).all():raise ArithmeticError('invalid component')
        return o

def measure(ly,repeat=False,envelope=False):
    assert not repeat or ly==16
    if repeat and envelope:raise ValueError('choose one protocol')
    tag="newenv" if envelope else ("rep" if repeat else "bridge")
    if not __debug__:raise RuntimeError('Assertions required')
    f=np.load(f'{tag}{ly}_draws.npz')
    st=Bridge(load(ly));seed=int(f['seed'])
    if envelope:assert seed=={16:84061,32:84067}[ly] and len(f['accept'])==272
    X=f['X'];stride=4
    assert X.shape==(80,40,ly*6)
    rows=np.arange(0,len(X),stride)[:,None]+np.random.default_rng(seed+20000).integers(stride,size=(len(X)//stride,X.shape[1]))
    y,m=hop(X[rows,np.arange(X.shape[1])],st.d['nn'],seed+10000)
    start=time.perf_counter()
    for k in range(4):
        fn=Path(f'{tag}{ly}_part{k}.npz')
        a=slice(k*20,(k+1)*20);b=slice(k*5,(k+1)*5)
        u=X[a]
        if fn.exists():
            with np.load(fn) as old:
                for field,t in [('X',u),('seed',seed),('m',m[b]),('rows',rows[b])]:
                    assert np.array_equal(old[field],t)
                assert old['x'].shape==(20,40,8,4) and old['y'].shape==(5,40,8,4)
            continue
        P=np.concatenate([u,y[b]],axis=0)
        v,idx=np.unique(P.reshape(-1,st.L),axis=0,return_inverse=True)
        print(k,'unique',len(v),'of',P.shape[:2],flush=True)
        results=[]
        for j in range(8):
            q=st.shift(v,j,True)
            results.append(q[idx.ravel()].reshape(*P.shape[:2],4))
            print(k,j,'elapsed',round(time.perf_counter()-start,2),flush=True)
        z=np.stack(results,-2)
        x=z[:20];target=f['o'][a]
        err=abs(x[...,0]-target[...,0]).max()
        assert err<1.e-7 and np.array_equal(x[...,1],target[...,1])
        meta={key:f[key] for key in ('warmup','initial_err','diag','accept','phase')} if k==0 else {}
        tmp=fn.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,X=u,x=x,y=z[20:],rows=rows[b],m=m[b],seed=seed,stride=stride,err=err,**meta)
        tmp.replace(fn)
        print('saved',fn,'max_log',err,flush=True)
if __name__=='__main__':measure(int(sys.argv[1]),"--repeat" in sys.argv,"--envelope" in sys.argv)
