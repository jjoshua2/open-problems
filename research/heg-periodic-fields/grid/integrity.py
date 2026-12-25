"""Verify saved local observables against each frozen model, including its Fourier weights."""
from pathlib import Path
import hashlib
import numpy as np
from joint2 import trial
from plane import data,bank
from verify import save


def inspect(key):
    d=data(key)
    path=Path("day/data",d["fit"]+".json")
    s=trial(d,d["fit"])
    assert d["valid"] and s.p.tolist()==d["p"]
    if s.spin=="gasP":
        np.testing.assert_array_equal(s.site,d["occupied"])
    x,y=bank("day/"+key)
    c,t,n=d["chainCount"],d["count"],s.n
    assert x.shape==(c,t,n,2) and y.shape==(c,t,8)
    assert x.dtype==y.dtype==np.float64
    sel=np.unique(np.r_[0,t//3,t//2,t-1])
    z=s.ev(x[:,sel].reshape(-1,n,2),2)
    e=y[:,sel].reshape(-1,8)
    h=s.kinetic(z)
    err=np.max(abs(np.c_[h+z[:,4],h-s.K*(z[:,5:]**2).sum(1),z[:,4]]-
                       np.c_[e[:,4:6],e[:,1]-e[:,2]]),axis=0)
    assert err.max()<1.e-5,(key,err)
    return dict(maxError=err,draws=len(z),seed=d["seed"],fit=d["fit"],
                modelSHA256=hashlib.sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    results={}
    streams=set()
    for f in sorted(Path("work/day").glob("grid*.npz")):
        name=f.stem
        if name=="gridFast10":
            assert not data(name)["valid"]
            continue
        check=inspect(name)
        assert check["seed"] not in streams
        streams.add(check["seed"])
        results[name]=check
    print(len(results),"bank checks",np.max([x["maxError"] for x in results.values()],axis=0))
    save("integrity",results)
