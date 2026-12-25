"""Fast postprocessing of the close-cell guide confirmations."""
from verify import save,pair
from report import read
from initial import label
from tailcost import compare
import numpy as np


def run(n,r):
    d=read(f"direct{n}r{r}TUVWXYZ")
    results=[]
    checks=[]
    for t in range(2):
        k="umbrella"+label("G",n,r,"D")+"t1"+str(t)+"s1"
        u=read(k)
        with np.load("work/grid/"+k+".npz") as f:
            y=f["rows"]
        q=y[:,:,4]*u["c"]/(6*n)
        check=compare([(y[:,:,0],y[:,:,1],y[:,:,3],q)])
        stats=u["stats"]
        e=stats["E"]["value"]
        results.append(e)
        checks.append(dict(key=k,tail=check,E=e,balance=stats["balance"]["value"],
                           pooledFluid=d["arms"][t]["E"],ESS=u["ESS"]))
    f=pair(*results)
    v,s=d["comparison"]["crystal"]["E"]
    b=pair(*[q["balance"] for q in checks])
    z=[f[0]-v,np.hypot(f[1],s)]
    print(n,r,"guide E / residual / gap",*[np.round(t,4) for t in (f,b,z)])
    return dict(arms=checks,guide=f,balance=b,pooledCrystal=[v,s],delta=z)


if __name__=="__main__":
    save("closeguide",{f"{n}r{r}":run(n,r) for n,r in [(64,30),(64,31),(128,31)]})
