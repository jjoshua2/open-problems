"""Local slopes of frozen trial contrasts with full kinetic/total covariance."""
import numpy as np
from report import read
from verify import save


def linear(c, a):
    b=np.asarray([c["E"][0],c["kinetic"][0]])
    return [a@b,np.sqrt(a@c["ETcov"]@a)]


def run(n):
    stages=("TUVWXYZ","TUVWXYZ","TUV","TUV") if n==64 else ("TUV","TUVWXYZ","TUV","TUV")
    c={r:read(f"direct{n}r{r}"+s)["comparison"] for r,s in enumerate(stages,30)}
    rows={}
    for r in range(30,34):
        z=c[r]
        d=dict(gap=z["E"],kinetic=z["kinetic"],potential=linear(z,np.array([1.,-1.])),
               slope=linear(z,np.array([-1.,-1.])/r),neighbor={})
        for b in (r-1,r+1):
            if b not in c:
                continue
            v,se=linear(z,np.array([r/b,r*(r-b)/b**2]))
            o,t=c[b]["E"]
            d["neighbor"][str(b)]=dict(pred=[v,se],error=[o-v,np.hypot(t,se)])
        rows[str(r)]=d
        print(n,r,*[np.round(d[k],4) for k in ("gap","kinetic","potential","slope")])
    return rows


if __name__=="__main__":
    save("physics",{str(n):run(n) for n in (64,128)})
