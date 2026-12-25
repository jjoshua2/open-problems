"""Nodal kinetic check by integrating over three displaced squared densities."""
import json, resource, sys, time
import os
from pathlib import Path
import numpy as np
from joint2 import trial
from plane import data,bank
from verify import save
from uncertainty import _autocov, _blocks
from scipy.special import logsumexp


def weight(logp):
    # logp[..., i, j] = log p(X + a_i - a_j). First column contains the targets.
    return np.exp(logp[...,0]-logsumexp(logp,axis=-1))


def toy():
    # Shifted-grid quadrature integrates the sum exactly after reindexing.
    m=512
    t=(np.arange(m)+.314)*2*np.pi/m
    a=np.array([0,31,-37])*2*np.pi/m
    y=t[:,None,None]+a[None,:,None]-a[None,None,:]
    p=np.sin(y)**2
    test=np.stack([np.ones((m,3)),np.cos(y[:,:,0]),1-1/np.tan(y[:,:,0])**2],axis=-1)
    w=weight(np.log(p))
    assert abs(w-p[:,:,0]/p.sum(-1)).max()<1e-14
    p0=p[:,0,0]
    def avg(f):
        return p0@f/p0.sum()
    ans=avg((w[:,:,None]*test).sum(1))
    assert np.max(abs(ans-[1.,0.,0.]))<1e-11
    return dict(estimate=ans,maxRaw=abs(test[:,0,2]).max(),maxMixture=abs((w*test[:,:,2]).sum(1)).max())


def row(s,x,y,rng,sigma):
    m=len(x)
    # Standard deviations match across all three edges of the triangle.
    u,v=rng.normal(size=(2,*x.shape))*sigma
    a=np.stack([np.zeros_like(u),u,(u+np.sqrt(3)*v)/2],axis=1)
    z=s.ev(x,2)
    def values(z):
        q=(z[:,5:]**2).sum(1)
        t=s.kinetic(z)
        return np.c_[t-s.K*q,t,t+z[:,4]]
    ref=values(z)
    np.testing.assert_allclose(ref[:,[0,2]],y[:,[5,4]],atol=1.e-6,rtol=1e-12)
    logs=np.broadcast_to(2*z[:,0,None,None],(m,3,3)).copy()
    num=np.empty((m,3,3))
    num[:,0]=ref
    for i in range(3):
        for j in range(3):
            if i==j:
                continue
            f=s.ev(x+a[:,i]-a[:,j], 2 if j==0 else 0)
            logs[:,i,j]=2*f[:,0]
            if j==0:
                num[:,i]=values(f)
    w=weight(logs)
    assert np.isfinite(w).all() and np.isfinite(num).all()
    r=np.einsum("ij,ijk->ik",w,num)
    norm=w.sum(1)
    return np.c_[ref[:,0],r[:,0],r[:,0]-ref[:,0],norm-1.,r[:,1]-norm*ref[:,1],
                 r[:,2]-norm*ref[:,2],w.max(1),ref[:,1],ref[:,2]]


def summarize(x):
    # Raw identity and mixture identity have zero expectations, with no ratio.
    m,t,_=x.shape
    x=x.copy()
    for j in (4,5):
        base=x[:,:,j+3]
        x[:,:,j]+=x[:,:,3]*(base-base.mean())
    x=x[:,:,:6]
    stats={}
    lag,_=_autocov(x)
    sizes=[2**j for j in range(2,t.bit_length()-1)]
    blocks=np.stack([_blocks(x,k) for k in sizes])
    for i,key in enumerate(("raw","mixture","paired","normMinusOne","kineticShift","energyShift")):
        f=x[:,:,i]
        def error(a):
            return [a.mean(),a.std(ddof=1)/np.sqrt(len(a))]
        stats[key]=dict(value=error(f.mean(1)),lagSE=np.sqrt(lag[i]/(m*t)),
             maxBlockSE=np.sqrt(blocks[:,i].max()/(m*t)),
             starts=error((f[::2]-f[1::2]).mean(1)),
             halves=error((f[:,:t//2]-f[:,t//2:]).mean(1)),
             quantiles=np.quantile(f,[0,.0001,.01,.5,.99,.9999,1]))
    return stats


def run(key,sigma=.043):
    start=time.monotonic()
    d=data(key)
    assert d["valid"] and d["spin"] in ("gasP","polar")
    s=trial(d,d["fit"])
    assert s.p.tolist()==d["p"]
    x,y=bank("day/"+key)
    rng=np.random.Generator(np.random.Philox(9000000+d["seed"]))
    assert y.shape[1]%2==0
    z=[]
    for a,b in zip(x,y):
        z.append(np.vstack([row(s,a[i:i+192],b[i:i+192],rng,sigma) for i in range(0,len(a),192)]))
    z=np.stack(z)
    stats=summarize(z)
    np.testing.assert_allclose(stats["raw"]["value"],d["pinBalance"],atol=1.e-6,rtol=0.)
    result=dict(key=key,sigma=sigma,seed=9000000+d["seed"],checks=toy(),stats=stats,
                peakKiB=resource.getrusage(0).ru_maxrss,seconds=time.monotonic()-start)
    print(key,"raw / mixture / norm",*[np.round(stats[k]["value"],5)
             for k in ("raw","mixture","normMinusOne")],result["seconds"],flush=True)
    save("mix"+key,result)


if __name__=="__main__":
    print(toy(),flush=True)
    for key in sys.argv[1:]:
        if os.environ.get("HEG_REPLAY")=="1" or not Path("grid/data/mix"+key+".json").exists():
            run(key)
