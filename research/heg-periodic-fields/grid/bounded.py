"""Bounded translation weights. Paired comparison on exactly the same pinned draws."""
import resource, sys, time
import os
from pathlib import Path
from itertools import product
import numpy as np
from plane import data, bank, State
from joint2 import trial
from initial import label
from verify import save
from order import measure
from uncertainty import _autocov, _blocks

MASS=.65


def integrate(s,X,old,seed):
    # Joint proposal. Choose a Gaussian shift with midpoint anchor, or
    # a uniform shift with a randomly selected endpoint anchor.
    assert s.spin=="polar" and not s.domain and s.elastic is None
    x=X.reshape(-1,s.n,2)
    rng=np.random.Generator(np.random.Philox(seed))
    k=len(x)
    a=rng.choice([0,-1,1],size=k,p=[MASS,(1-MASS)/2,(1-MASS)/2])
    c=s.cell
    sigma=np.sqrt(2/(s.n*s.p[0]))
    f=rng.standard_normal((k,2))*sigma@np.linalg.inv(c)
    f-=np.rint(f)
    f[a!=0]=rng.uniform(-.5,.5,((a!=0).sum(),2))
    h=f@c
    g=sum(np.exp(-.5*np.square((h+j@c)/sigma).sum(1))
          for j in np.array(list(product(range(-3,4),repeat=2))))
    g*=np.linalg.det(c)/(2*np.pi*sigma**2)
    rows=old.copy().reshape(-1,8)
    checks=[]
    for j in range(0,k,256):
        sl=slice(j,j+256)
        z=x[sl]
        center=z-a[sl,None,None]*h[sl,None,:]/2
        left=center-h[sl,None,:]/2
        right=center+h[sl,None,:]/2
        # Drop the common Fourier log for the ratio. Restore derivatives to
        # both endpoints for the Laplacian and gradient product.
        m=State.ev(s,center)[:,0]
        l=State.ev(s,left,1)
        r=State.ev(s,right,1)
        u=s.basis.ev(z,s.w)
        for v in (l,r):
            v[:,2]+=u[:,1]
            v[:,5:]+=u[:,2:]
        if j==0:
            for t,w in ((left,l),(right,r)):
                val=s.ev(t[:8],1)
                np.testing.assert_array_equal(val[:,1],w[:8,1])
                np.testing.assert_allclose(val[:,0]-u[:8,0],w[:8,0],atol=1.e-8,rtol=0)
                err=max(abs(s.kinetic(val)-s.kinetic(w[:8])).max(),
                        abs(val[:,5:]-w[:8,5:]).max())
                assert err<1.e-5,err
                checks.append(err)
        den=np.logaddexp(np.log(MASS*g[sl])+2*m,
            np.log((1-MASS)/2)+np.logaddexp(2*l[:,0],2*r[:,0]))
        w=l[:,1]*r[:,1]*np.exp(l[:,0]+r[:,0]-den)
        t=(s.kinetic(l)+s.kinetic(r))/2
        b=t-s.K*(l[:,5:]*r[:,5:]).sum(1)
        potential=rows[sl,1]-rows[sl,2]
        rows[sl,:4]=np.c_[w,potential+t,t,b]
    assert np.isfinite(rows).all() and abs(rows[:,0]).max()<=1/(1-MASS)+1.e-9
    return rows.reshape(old.shape),checks


def compare(old,new):
    m,t=old.shape[:2]
    def terms(y):
        w,e=y[:,:,0],y[:,:,1:4]
        num=(w[:,:,None]*e).sum(1)
        den=w.sum(1)
        assert min(den)>0
        val=num.sum(0)/den.sum()
        loo=(num.sum(0)-num)/(den.sum()-den[:,None])
        inf=w[:,:,None]*(e-val)/w.mean()
        return val,loo,inf
    v,u,z=terms(old)
    a,b,c=terms(new)
    x=np.concatenate([z,c,c-z],axis=-1)
    covars=np.cov(np.c_[u,b,b-u].T,bias=True)*(m-1)
    vals=np.r_[v,a,a-v]
    lag,stats=_autocov(x)
    blocks=np.stack([_blocks(x,2**j) for j in range(2,t.bit_length()-1)])
    ans={}
    for i,k in enumerate(["old","oldT","oldBalance","new","newT","newBalance",
                          "shift","shiftT","shiftBalance"]):
        f=x[:,:,i]
        def split(p):
            return [p.mean(),p.std(ddof=1)/np.sqrt(len(p))]
        ans[k]=dict(value=[vals[i],np.sqrt(covars[i,i])],lagSE=np.sqrt(lag[i]/(m*t)),
             maxBlockSE=np.sqrt(blocks[:,i].max()/(m*t)),tau=stats["tau"][i],
             starts=split((f[::2]-f[1::2]).mean(1)),halves=split((f[:,:t//2]-f[:,t//2:]).mean(1)))
    for k,y in [("old",old),("new",new)]:
        w=y[:,:,0]
        ans[k].update(ESS=w.mean()**2/(w*w).mean(),maxRel=abs(w/w.mean()).max(),
                      maxAbs=abs(w).max(),meanSign=w.mean()/abs(w).mean())
    return ans


def remeasure(key):
    name="shift"+key
    if os.environ.get("HEG_REPLAY")!="1" and Path("grid/data/"+name+".json").exists():
        return
    tic=time.monotonic()
    d=data(key)
    seed=d["seed"]+7100000
    x,y=bank("day/"+key)
    s=trial(d,d["fit"])
    assert d["valid"] and d["p"]==s.p.tolist()
    alt,checks=integrate(s,x,y,seed)
    out=compare(y,alt)
    np.testing.assert_allclose(out["old"]["value"],d["E"],atol=1e-6,rtol=0.)
    np.savez("work/grid/"+name+".npz",rows=alt)
    del x
    order=measure(key,draws=192,alternative=alt)
    out.update(order=order,key=key,seed=seed,checks=checks,seconds=time.monotonic()-tic,
               peakKiB=resource.getrusage(0).ru_maxrss)
    print(key,"shift",np.round(out["shift"]["value"],4),
          "max",*[round(out[k]["maxRel"],2) for k in ("old","new")],
          round(out["seconds"],1),flush=True)
    save(name,out)


if __name__=="__main__":
    for n in (64,128):
        for r in (33,30,31,32):
            for k in sys.argv[1]:
                for j in ("11","10"):
                    remeasure(label("C",n,r,k)+j)
