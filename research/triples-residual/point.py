"""Recheck the most influential held-out gas positions without AD."""
import numpy as np,os,json
from pathlib import Path
import jax
jax.config.update("jax_enable_x64",True)
from features import Basis
from sample import potential,state,params,m,job
b=Basis(job)
d=b.d;n=b.sites
base=dict(model=f"HEG{d}D",lattice="sc" if d==3 else "square",params=dict(N_up=n//2,N_dn=n//2,rs=b.rs))
p=dict(np.load(params))
apply=state.build(base)
val=jax.jit(lambda x:apply(p,x))
out={}
c=np.array(json.loads(Path(f"data/{job}.json").read_text())["arms"]["selected"])
for phase in ("fresh","confirm"):
    a=np.load(f"{phase}/sample.npz")
    ix=json.loads(Path(f"results/{job}-omissions.json").read_text())[phase]["point_index"]
    x=a["X"][ix]
    v=potential(x[None,:],b.L,d,3.95)[0]
    expected=a["E"][ix]
    g=b.gas(x[None])[2][0]@c[1:]
    def finite(h):
        X=x.ravel()+np.concatenate([np.zeros((1,n*d))]+[q*h*np.eye(n*d) for q in [-2,-1,1,2]])
        S,L=map(np.asarray,val(X))
        f=b.gas(X.reshape(-1,n,d),False)[1]@c[1:]
        w=S[1:]*S[0]*np.exp(L[1:]-L[0])
        d2=np.array([-1,16,16,-1])@(w-1).reshape(4,-1)/(12*h*h)
        grad=np.array([1,-8,8,-1])@f[1:].reshape(4,-1)/(12*h)
        return dict(energy=float((v-.5*d2.sum())/n),dlog=float(abs(L[0]-a["A"][ix])),
                    sign=bool(S[0]==a["S"][ix]),grad_err=float(abs(g.ravel()-grad).max()))
    rows=[finite(b.rs*h) for h in (.0004,.0002)]
    out[phase]=dict(ix=ix,energy=float(expected),checks=rows)
    print("RECHECK",job,phase,out[phase])
    assert all(r["sign"] and r["dlog"]<1e-8 and r["grad_err"]<1e-7 for r in rows)
    assert min(abs(r["energy"]-expected) for r in rows)<1e-5
Path("point.json").write_text(json.dumps(out,indent=2)+"\n")
