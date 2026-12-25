"""Measure tail mass, original residual and energy sensitivity on disjoint proposals."""
from pathlib import Path
import numpy as np
from report import read
from verify import save
from plane import data
from initial import label
from uncertainty import _delete


def compare(banks):
    stats={}
    for cutoff in (2.,5.,10.,25.):
        moments=[]
        counts=0
        for w,e,r,q in banks:
            high=q>cutoff
            counts+=int(high.sum())
            # Include denominator covariance in the hard-truncation sensitivity.
            a=np.stack([w,w*high,w*r,w*r*high,w*e,w*e*(~high),w*(~high)],axis=-1)
            moments.append(a.sum(1))
        def metrics(x):
            p,f,b,g,e,lo,h=x.T
            return np.array([f/p,b/p,g/p,e/p,e/p-lo/h]).T
        tot=sum(v.sum(0) for v in moments)
        var=0
        for v in moments:
            m=len(v)
            loo=metrics(tot+(v.sum(0)-m*v)/(m-1))
            var+=(m-1)*loo.var(axis=0)
        stats[str(cutoff)]=dict(counts=counts,**dict(zip(
            ("mass","raw","tail","E","EminusTrimmed"),np.c_[metrics(tot),np.sqrt(var)])))
    return stats


def main():
    out={}
    for f in sorted(Path("grid/data").glob("umbrellagrid*json")):
        name=f.stem
        d=read(name)
        n,r,j=d["n"],d["rs"],d["tw"]
        c=6*n
        stages="TUVWXYZ" if (n,r) in [(64,30),(64,31),(128,31)] else "TUV"
        jobs=[]
        for stage in stages:
            key=label("G",n,r,stage)+"1"+str(j)
            assert data(key)["fit"]==d["fit"]
            with np.load("work/day/"+key+".npz") as b:
                y=b["rows"]
            k=5e5/(n*r*r)
            jobs.append((y[:,:,0],y[:,:,1],y[:,:,3],(y[:,:,2]-y[:,:,3])/(k*c)))
        with np.load("work/grid/"+name+".npz") as b:
            y=b["rows"]
        u=[(y[:,:,0],y[:,:,1],y[:,:,3],y[:,:,4]*d["c"]/c)]
        h=compare(jobs)
        alt=compare(u)
        out[name]=dict(direct=h,umbrella=alt,stages=stages)
        print(name,*[np.round(v["10.0"][k],4) for v in (h,alt) for k in ("tail","EminusTrimmed")])
    save("tailcost",out)


if __name__=="__main__":
    main()
