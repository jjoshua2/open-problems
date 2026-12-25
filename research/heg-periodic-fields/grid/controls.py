"""Check divergence formulas and freeze control coefficients on the N=64 pilots."""
import os
from pathlib import Path
import numpy as np
import time,sys
import stein
from report import read, jobs
from verify import save
from plane import data,bank
from joint2 import trial
from uncertainty import contrast


def vector(s,x):
    # Single frame. Different implementation from stein.fields.
    from validation import nearest
    d,_=nearest(s,x[:,None]-x[None,:])
    v=[(d*np.maximum(0,1-(d*d).sum(2)/r**2)[:,:,None]**3).sum(1) for r in stein.RADII]
    g=2*np.pi*np.linalg.inv(s.unit.T)
    q=np.array([g[0],g[1],-g.sum(0)])
    a=x@q.T
    v.append(-2/s.n*np.sin(a[:,None]-a[None,:]).sum(1)@q)
    return np.stack(v)


def check(key):
    d=data(key)
    s=trial(d,d["fit"])
    # Compare divergence at a subset of coordinates by directional finite differences.
    x=bank("day/"+key)[0][0,-1].copy()
    g=s.ev(x)[0,5:].reshape(s.n,2)
    ans=stein.fields(x[None],g[None],s.L,s.unit,s.K)[0]
    def trace(h):
        v=2*(vector(s,x)*g).sum((1,2))
        for j in range(s.n):
            for a in range(2):
                y=x.copy()
                y[j,a]+=h
                p=vector(s,y)[:,j,a]
                y[j,a]-=2*h
                m=vector(s,y)[:,j,a]
                v+=(p-m)/(2*h)
        return s.K*v
    err=abs(trace(1.e-5)-ans)
    assert err.max()<5.e-5,err
    print("control",key,err,flush=True)
    return err


def fit():
    checks={k:check(k) for k in ("gridG64r30A10","gridC64r30A11","gridFrozen10")}
    params={p:stein.train([f"grid{p}64r30A1{j}" for j in (0,1)]) for p in "GC"}
    save("pilot",dict(checks=checks,params=params))
    for p,c in params.items():
        print(p,c["beta"],c["pilotBlockSDRatio"],flush=True)


def evaluate(stage):
    params=read("pilot")["params"]
    for n in (64,128):
        for r in range(30,34):
            name=f"cv{n}r{r}{stage}"
            if os.environ.get("HEG_REPLAY")!="1" and Path("grid/data/"+name+".json").exists():
                continue
            arms=[stein.score(k,params[p]) for k,p in zip(jobs(n,r,stage),"GGCC")]
            c=contrast(*arms)
            print(name,c["E"],c["EBlockSE"],c["warnings"],flush=True)
            save(name,dict(comparison=c,arms=arms))


if __name__=="__main__":
    if sys.argv[1]=="fit":
        fit()
    else:
        evaluate(sys.argv[1])
