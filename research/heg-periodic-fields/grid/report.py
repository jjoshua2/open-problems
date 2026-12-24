"""Holdout and trajectory analysis. All gaps are fluid minus crystal."""
from pathlib import Path
import json, sys, time, resource
import numpy as np

from initial import label
from verify import save
from uncertainty import summary, contrast
from plane import data


def read(k):
    return json.loads(Path("grid/data",k+".json").read_text())


def jobs(n,r,stages):
    return [[label(p,n,r,s)+t for s in stages] for p in "GC" for t in ("10","11")]


def et_covariance(keys):
    # Stratified delete-chain errors with E-T covariance, signed denominator retained.
    blocks = []
    for key in keys:
        with np.load("work/day/"+key+".npz") as f:
            y = f["rows"]
        w = y[:,:,0]
        a = np.stack([w.sum(1), (w*y[:,:,1]).sum(1), (w*y[:,:,2]).sum(1)],-1)
        blocks.append(a)
    total = sum(a.sum(0) for a in blocks)
    cov = np.zeros((2,2))
    for a in blocks:
        m = len(a)
        x = total+(a.sum(0)-m*a)/(m-1)
        assert (x[:,0]>0).all()
        cov += (m-1)*np.cov((x[:,1:]/x[:,:1]).T,bias=True)
    return cov


def readout(n,r,stages):
    sets = jobs(n,r,stages)
    arms = [summary(s) for s in sets]
    comp = contrast(*arms)
    cov = sum(et_covariance(k) for k in sets)/4
    np.testing.assert_allclose(np.sqrt(cov.diagonal()), [comp[f][1] for f in ("E","kinetic")],atol=1.e-7)
    comp.update(ETcov=cov)
    print(stages,n,r,"gap",np.round(comp["E"],4),"block",round(comp["EBlockSE"],3),
          "warning",comp["warnings"],flush=True)
    return dict(comparison=comp, arms=arms)


def linear(x, coeff):
    # x includes multiple independent cells. For each coefficient use both E and T.
    m,v=0.,0.
    for r,u in coeff.items():
        c=x[str(r)]["comparison"]
        m+=np.dot(u,[c["E"][0],c["kinetic"][0]])
        v+=np.array(u)@c["ETcov"]@np.array(u)
    return [m,np.sqrt(v)]


def predictions(x):
    out={}
    for r in [31,32]:
        rows={}
        t = np.log(r/30)/np.log(33/30)
        rules = {"linearQ":{30:[(33-r)/3*(30/r)**2,0],33:[(r-30)/3*(33/r)**2,0]},
                 "logDensity":{30:[1-t,0],33:[t,0]}}
        for a in (30,33):
            rules["frozen"+str(a)] = {a:[a/r,a*(a-r)/r**2]}
        for rule,u in rules.items():
            rows[rule] = dict(pred=linear(x,u), observedMinusPred=linear(x,
                {r:[1,0],**{k:-np.asarray(a) for k,a in u.items()}}))
        out[str(r)] = rows
    return out


def main(stages):
    results={}
    start=time.monotonic()
    for n in (64,128):
        x={}
        for r in (30,33,31,32):
            x[str(r)]=readout(n,r,stages)
        results[str(n)]=dict(cells=x, prediction=predictions(x))
    results["seconds"]=time.monotonic()-start
    results["peakKiB"]=resource.getrusage(0).ru_maxrss
    save("direct"+stages,results)


def trajectory(stages):
    # Compact signed trajectory from sidecars, with full raw blocks for held-out jobs elsewhere.
    z={}
    for n in (64,128):
        for r in (30,31,32,33):
            for stage in stages:
                k=f"{n}r{r}{stage}"
                keys=[a[0] for a in jobs(n,r,stage)]
                d=[data(s) for s in keys]
                assert all(x["valid"] for x in d)
                a,b=np.array([x["E"] for x in d]).T
                score=[(a[0]+a[1]-a[2]-a[3])/2,np.linalg.norm(b)/2]
                z[k]=dict(keys=keys,E=[x["E"] for x in d],gap=score,
                          seconds=sum(x["seconds"] for x in d),peakKiB=max(x["peakKiB"] for x in d))
                print(k,np.round(score,3),int(z[k]["seconds"]))
    save("trajectory"+stages,z)


if __name__=="__main__":
    if sys.argv[1]=="path":
        trajectory(sys.argv[2])
    else:
        for k in sys.argv[1:]:
            main(k)
