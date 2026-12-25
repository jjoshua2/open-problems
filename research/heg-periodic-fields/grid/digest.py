"""Make a small cross-cell digest without replaying the Monte Carlo."""
from pathlib import Path
import json
import numpy as np
from report import read, jobs
from verify import save
from plane import data
from initial import label
from order import stats
from observables import average


def short(d):
    c=d["comparison"]
    return dict(fluid=c["gas"]["E"],crystal=c["crystal"]["E"],delta=c["E"],
                block=c["EBlockSE"],lag=c["ELagSE"],spread=c["twist11Minus10"]["E"],
                twists={t:dict(gap=c["byTwist"][t]["E"],fluid=d["arms"][j]["E"],
                               crystal=d["arms"][j+2]["E"]) for j,t in enumerate(("10","11"))},
                maxWeight=max(v["wTail"][-1] for v in d["arms"]),
                minESS=min(v["ESS"] for v in d["arms"]),warnings=c["warnings"])


def roots(a,b,r):
    # Zero of linear Q through adjacent densities. Delta method conditional on the chosen bracket.
    x,y=np.array(a)*r**2,np.array(b)*(r+1)**2
    d=y[0]-x[0]
    return [r-x[0]/d,np.hypot(y[0]*x[1],x[0]*y[1])/d**2]


def shift_stats(keys):
    # Both estimators on the same pinned configurations. Keep the paired deletion.
    means=[]
    orders=[]
    for key in keys:
        a=read("shift"+key)
        orders.append(a["order"]["estimate"])
        with np.load("work/day/"+key+".npz") as f:
            y=f["rows"]
        with np.load("work/grid/shift"+key+".npz") as f:
            z=f["rows"]
        assert np.array_equal(y[:,:,4],z[:,:,4])
        means.append(np.stack([(q[:,:,0]*q[:,:,j]).sum(1) if j else q[:,:,0].sum(1)
                              for q in (y,z) for j in (0,1)],-1))
    def ratio(x):
        a,b,c,d=x.T
        assert a.min()>0 and c.min()>0
        return np.array([b/a,d/c,d/c-b/a]).T
    totals=sum(a.sum(0) for a in means)
    var=0
    for a in means:
        m=len(a)
        loo=ratio(totals+(a.sum(0)-m*a)/(m-1))
        var+=(m-1)*loo.var(0)
    return np.c_[ratio(totals),np.sqrt(var)],average(orders)


def table():
    raw=read("directTU")
    order=read("order")
    out={}
    close=[(64,30),(64,31),(128,31)]
    for n in (64,128):
        pred=raw[str(n)]["prediction"]
        print(n,"interior residuals",[(r,k,np.round(v["observedMinusPred"],4)) for r,p in pred.items() for k,v in p.items()])
        rows={}
        for r in range(30,34):
            label0=f"{n}r{r}"
            d=raw[str(n)]["cells"][str(r)]
            pooled="TUVWXYZ" if (n,r) in close else "TUV"
            a=short(d)
            b=short(read("direct"+label0+pooled))
            v=short(read("direct"+label0+pooled[2:]))
            stats=[shift_stats(k) for k in jobs(n,r,"TU")[2:]]
            values,errors=np.array([s[0] for s in stats]).T
            bound,shift=values[1:].mean(1)
            eb,es=np.linalg.norm(errors[1:],axis=1)/2
            fg,eg=a["fluid"]
            ctrl=dict(crystal=[bound,eb],shift=[shift,es],delta=[fg-bound,np.hypot(eg,eb)])
            c=order[label0]
            signals=dict(gas=c["G"]["equal"],crystal=c["C"]["equal"],
                         newCrystal=average([s[1] for s in stats]))
            for k in signals:
                signals[k]={name:v for name,v in signals[k].items() if name in
                        ("Bragg","background","minimum","quarter","half","offAxis") or name.endswith(("connected6","raw6"))}
            rows[str(r)]=dict(primary=a,confirmation=v,pooled=b,pooledStages=pooled,
                              bounded=ctrl,order=signals)
            print(label0,"E",*[np.round(b[k],4) for k in ("fluid","crystal","delta")],
                  "block",round(b["block"],3),"twists",*[np.round(z["gap"],3) for z in b["twists"].values()],
                  "bounded TU",np.round(ctrl["delta"],4),"shift",np.round(ctrl["shift"],3))
        i=30 if n==64 else 31
        root={k:roots(rows[str(i)][k]["delta"],rows[str(i+1)][k]["delta"],i)
              for k in ("primary","pooled","bounded")}
        print("roots",n,root)
        out[str(n)]=dict(cells=rows,descriptiveRoots=root,forecast=pred)
    save("digest",out)


if __name__=="__main__":
    table()
