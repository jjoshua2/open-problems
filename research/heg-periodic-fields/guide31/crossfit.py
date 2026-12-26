"""Force via signed sums over WXY. Metric from a separate T subsample."""
import ctypes as ct
import hashlib
from pathlib import Path
import time,resource,sys
import numpy as np
from densities import Basis
from plane import data,out
from gram import gram
from report31 import archived
from stats31 import write
from transfer import K


class Values:
    def __init__(self,b):
        self.b=b
        modes={tuple(u):i for i,u in enumerate(b.g)}
        self.opp=np.array([modes[tuple(-u)] for u in b.g],dtype=np.int32)
        assert np.max(abs(b.g))<=32 and np.array_equal(b.g[self.opp],-b.g)
        self.fn=ct.CDLL('./work/guide31/values.so').scalar_rows
        I,V=ct.c_int,ct.c_void_p
        self.fn.argtypes=[I,I,I,V,V,V,I,I,V,V,V,V]
        self.fn.restype=None
        for a in [b.g,b.term,self.opp]:
            assert a.flags.c_contiguous and a.dtype==np.int32
        for a in [b.B,b.coef]:
            assert a.flags.c_contiguous and a.dtype==np.float64

    def __call__(self,x):
        b=self.b
        x=np.ascontiguousarray(x,dtype=np.float64).reshape(-1,b.n,2)
        z=np.empty((len(x),len(b.names)))
        ptr=lambda a:a.ctypes.data
        self.fn(len(x),b.n,len(b.g),ptr(b.B),ptr(b.g),ptr(self.opp),
                len(b.names),len(b.term),ptr(b.term),ptr(b.coef),ptr(x),ptr(z))
        return z


def original(p,stage,t):
    key=f'grid{p}128r31{stage}1{t}'
    meta=data(key)
    fit=f'grid{p}128r31D'
    sig=archived('integrity')[key]
    assert meta["valid"] and meta["fit"]==fit and meta["seed"]==sig["seed"]
    assert hashlib.sha256(Path("day/data",fit+".json").read_bytes()).hexdigest()==sig["modelSHA256"]
    with np.load(Path('work/day',key+'.npz')) as f:
        x,y=f["x"],f["rows"]
    assert x.shape[:2]==y.shape[:2] and x.shape[0]==12 and x.shape[2:]==(128,2)
    w=y[:,:,0]
    assert (w.sum()-w.sum(1)).min()>0
    np.testing.assert_allclose((w*y[:,:,1]).sum()/w.sum(),meta["E"][0],atol=1.e-7,rtol=0)
    return x,y


def metric(p,basis,values):
    a=np.zeros((len(basis.names),)*2)
    logs=[]
    details=[]
    for t in (0,1):
        x,y=original(p,'T',t)
        idx=np.linspace(0,x.shape[1],24,endpoint=False,dtype=int)
        w=y[:,idx,0].ravel()
        assert w.sum()>0
        inputs=x[:,idx].reshape(-1,128,2)
        f=values(inputs)
        logs.append(f-f.mean(0))
        err=0.
        for j in range(0,len(inputs),32):
            z=basis.ev(inputs[j:j+32])
            err=max(err,np.max(abs(z[:,:,0]-f[j:j+32])))
            v=w[j:j+32]
            for sign in (1,-1):
                mask=v*sign>0
                if mask.any():
                    a+=sign*K/(2*w.sum())*gram(z[mask,:,2:]*np.sqrt(abs(v[mask]))[:,None,None])
        assert err<1.e-9
        details.append(dict(valuesMaxError=err,sign=w.sum()/abs(w).sum(),maxRelativeWeight=max(abs(w))/w.mean()))
    assert a.diagonal().min()>0
    return a,np.vstack(logs),details


def force(p,stage,t,values):
    x,y=original(p,stage,t)
    w=y[:,:,0].reshape(-1,1)
    e=y[:,:,1].reshape(-1,1)
    we=w*(e-np.sum(w*e)/w.sum())
    x=x.reshape(-1,128,2)
    f=np.zeros(len(values.b.names))
    for j in range(0,len(x),4096):
        v=values(x[j:j+4096])
        f+=we[j:j+len(v),0]@v
    return f/w.sum()


def fit(p):
    start=time.monotonic()
    parent=f"grid{p}128r31D"
    d=data(parent)
    b=Basis(128,**d['basis'])
    assert b.names==d["names"]
    v=Values(b)
    G,O,checks=metric(p,b,v)
    diag=np.sqrt(G.diagonal())
    A=G/np.outer(diag,diag)
    low=float(np.linalg.eigvalsh(A).min())
    # If the signed empirical metric is indefinite, keep enough ridge to restore SPD.
    ridge=.05+max(0.,-low)
    print(p,"metric",time.monotonic()-start,low,ridge,checks,flush=True)
    F=[]
    for stage in 'WXY':
        F.append(np.mean([force(p,stage,t,v) for t in range(2)],0))
        print(p,stage,time.monotonic()-start,flush=True)
    F=np.array(F)
    H=A+np.eye(len(A))*ridge
    steps=-np.linalg.solve(H,(F/diag).T).T/diag
    scores=-F@steps.T
    np.testing.assert_allclose(scores,scores.T,atol=1.e-10)
    off=(scores.sum()-np.trace(scores))/6
    per=steps.mean(0)
    cost=per@G@per
    assert cost>0
    sd=np.std(O@per)
    alpha=min(1.,max(0.,off/cost),.15/max(sd,1e-15))
    model={k:d[k] for k in ("params","n","rs","basis","names","spin","ceiling","inverseWidth") if k in d}
    keys=[f"grid{p}128r31{s}1{t}" for s in "TWXY" for t in (0,1)]
    model.update(parent=parent,w=d['w']+alpha*per,train=keys)
    out("guide31"+p+"Cross",model)
    meta=dict(model=parent,train=keys,direction=per,checks=checks,ridge=ridge,low=low,
              scores=scores,cost=cost,apparent=scores.mean(),corrected=off,sd=sd,alpha=alpha,
              predicted=2*alpha*off-alpha**2*cost,seconds=time.monotonic()-start,
              peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    write("step"+p,meta)
    print(p,{k:meta[k] for k in ("apparent","corrected","cost","sd","alpha","predicted")},flush=True)


if __name__=='__main__':
    for p in sys.argv[1:]:
        fit(p)
