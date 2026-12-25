"""Evaluate held-out charge and bond order, averaging independent estimates."""
import os
from pathlib import Path
import time, resource
import numpy as np
from report import jobs, read
from order import measure
from verify import save


def average(ds):
    assert all(set(d)==set(ds[0]) for d in ds)
    ans={}
    for k in ds[0]:
        z=np.array([d[k] for d in ds])
        ans[k]=[z[:,0].mean(),np.linalg.norm(z[:,1])/len(z)]
    return ans


def main():
    start=time.monotonic()
    out={}
    for n in (64,128):
        for r in range(30,34):
            group=f"{n}r{r}"
            name="orders"+group
            if os.environ.get("HEG_REPLAY")=="1" or not Path("grid/data/"+name+".json").exists():
                samples=[[measure(key,draws=192) for key in arm] for arm in jobs(n,r,"TU")]
                save(name,samples)
            samples=read(name)
            means=[average([s["estimate"] for s in arm]) for arm in samples]
            out[group]={}
            for j,p in enumerate("GC"):
                x=means[j*2:j*2+2]
                y=average(x)
                print(name,p,"S(G)/N",y["Bragg"],"other",y["background"],flush=True)
                out[group][p]=dict(equal=y,ten=x[0],eleven=x[1])
    out["seconds"]=time.monotonic()-start
    out["peakKiB"]=resource.getrusage(0).ru_maxrss
    save("order",out)


if __name__=="__main__":
    main()
