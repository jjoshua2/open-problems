"""Validate table, recompute signed overlap gates, and report resource usage."""
from pathlib import Path
import json,resource,time,re
import numpy as np
from report import read
from verify import save
from plane import data
from initial import label
from shrink import path,extract,result


def totals(keys):
    m=[data(k) for k in keys]
    return dict(jobs=len(m),wall=sum(x["seconds"] for x in m),
                peakKiB=max(x["peakKiB"] for x in m),
                draws=sum(x.get("count",0)*x.get("chainCount",0) for x in m))


def check():
    tab=read("digest")
    lines=[l for l in Path("grid/README.md").read_text().splitlines() if l.startswith(("|64|","|128|"))]
    assert len(lines)==8
    for l in lines:
        n,r,*v=l.split("|")[1:-1]
        d=tab[n]["cells"][r]
        m=d["pooled"]
        expected=[d["primary"]["delta"],m["fluid"],m["crystal"],m["delta"],
                  m["twists"]["10"]["gap"],m["twists"]["11"]["gap"],[m["block"]]]
        assert len(v)==len(expected)
        for s,a in zip(v,expected):
            obs=[float(t) for t in s.replace("−","-").split(" ± ")]
            assert np.max(abs(np.array(obs)-np.asarray(a)))<.0051,(l,s,a)
    return True


def signed():
    audit={}
    repeat=read("smoothRepeat")
    for n in (64,128):
        for r in range(30,34):
            for p in "CG":
                name=label(p,n,r,"Smooth")
                d=read(name)
                assert d["fitOK"]
                z=repeat[name]["paired"]
                for stage in "TU":
                    # Reconstruct delete-chain normalizations by reading one small
                    # Fourier combination per bank. No extra native gradients.
                    _,delta=path(p,n,r)
                    a=np.array(d["coefficients"])
                    from densities import Basis
                    model=data(name)
                    b=Basis(n,**model["basis"])
                    from plane import bank
                    for t in ("10","11"):
                        k=label(p,n,r,stage)+t
                        x,y=bank("day/"+k)
                        w=y[:,:,0]
                        u=np.stack([b.ev(v,a@delta)[:,0] for v in x])
                        h=w*np.exp(2*(u-u.max()))
                        z0=d["holdout" if stage=="U" else "training"]["twists"][int(t[1])]
                        assert h.sum()>0 and (h.sum()-h.sum(1)).min()>0
                        np.testing.assert_allclose(z0["signed"],h.mean()**2/(h*h).mean(),atol=1e-9)
                        audit[k]=dict(signed=z0["signed"],maxRel=z0["tail"],
                                      minDelete=1-h.sum(1).max()/h.sum())
                for i,t in enumerate(("10","11")):
                    u=z["twists"][i]
                    audit[label(p,n,r,"V")+t]=dict(signed=u["signed"],maxRel=u["tail"],
                        minDelete=u["minDeleteMass"])
    return audit


def main():
    start=time.monotonic()
    check()
    valid=read("integrity")
    keys=list(valid)
    costs={k:totals([u for u in keys if re.search(fr"grid[CG]{n}r3[0-3]{s}1[01]$",u)])
           for n in (64,128) for s in "ABCTUVWXYZ" for k in [str(n)+s]}
    for n in (64,128):
        costs[f"fit{n}"]=totals([label(p,n,r,s) for p in "GC" for r in range(30,34) for s in "BCD"])
    print("costs",costs,flush=True)
    overlap=signed()
    items=list(overlap.values())
    minDelete=min(a["minDelete"] for a in items)
    minESS=min(a["signed"] for a in items)
    assert minDelete>0
    print("overlap",minESS,minDelete,flush=True)
    save("quality",dict(energiesChecked=True,resources=costs,allDirect=totals(keys),
         modelsChecked=len(set(v["fit"] for v in valid.values())),overlap=overlap,
         seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=="__main__":
    main()
