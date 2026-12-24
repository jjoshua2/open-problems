"""Reconcile the direct HMC and Langevin streams. Never include the failed first ramp."""
from uncertainty import summary
import json
import numpy as np
from pathlib import Path


def save(name, d):
    p=Path("grid/data/"+name+".json")
    tmp=p.with_suffix(".tmp")
    tmp.write_text(json.dumps(d,allow_nan=False,indent=1,default=lambda a:a.tolist())+"\n")
    tmp.replace(p)


def pair(x,y):
    return [float((x[0]+y[0])/2), float(np.hypot(x[1],y[1])/2)]


def verify():
    r={}
    for case in ("Frozen","Mala","Pooled"):
        keys = ("Frozen","Mala") if case=="Pooled" else (case,)
        jobs = [summary(["grid"+k+t for k in keys]) for t in ("10","11")]
        avg = {k:pair(jobs[0][k],jobs[1][k]) for k in ("E","kinetic","balance","bound")}
        r[case]=dict(twists=jobs,average=avg)
        print(case,avg,[x["warnings"] for x in jobs])
    save("frozen",r)


if __name__ == "__main__":
    verify()
