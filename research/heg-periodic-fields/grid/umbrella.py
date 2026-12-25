"""Sample |psi|^2 + |grad psi|^2 / c and recover the original raw kinetic identity."""
import sys,time,resource
import os
from pathlib import Path
import json

import numpy as np
from gas import Gas
from initial import label
from verify import save
from uncertainty import _autocov, _blocks, _motion


def q(z):
    return np.einsum("ij,ij->i",z[:,5:],z[:,5:])


def leap(s,x,z,v,h,steps,c):
    # A position-only kick is volume preserving even without a force potential.
    # Taper its norm near nodes. The acceptance test uses the full target ratio.
    def kick(u):
        norm=q(u)[:,None]
        scale=np.hypot(1,np.maximum(0,norm/c-1.3))
        return np.clip(h*u[:,5:]/scale,-1.1,1.1)
    v=v+kick(z)
    for i in range(steps):
        x=x+h[:,:,None]*v.reshape(x.shape)
        z=s.ev(x)
        v=v+(1 if i==steps-1 else 2)*kick(z)
    return x,z,-v


def sample(s,seed,c,count,burn,chains,steps,step):
    rng=np.random.Generator(np.random.PCG64DXSM(seed))
    x=s.guarded(rng,chains)
    z=s.ev(x)
    def target(z):
        return 2*z[:,0]+np.log1p(q(z)/c)
    def interval():
        return step*rng.uniform(.84,1.16,(chains,1))
    v=rng.normal(size=z[:,5:].shape)
    h=interval()
    a=leap(s,x,z,v,h,steps,c)
    y,w,r=leap(s,*a,h,steps,c)
    reverse=max(abs(y-x).max(),abs(r-v).max())
    assert reverse<1.e-6,reverse
    X=[]
    acc=np.zeros((2,chains))
    for i in range(-burn,count):
        v=rng.normal(size=z[:,5:].shape)
        y,w,r=leap(s,x,z,v,interval(),steps,c)
        def mh(y,w,change,k):
            hit=np.log(rng.random(chains))<target(w)-target(z)+change
            x[hit]=y[hit]
            z[hit]=w[hit]
            if i>=0:
                acc[k]+=hit
        mh(y,w,.5*((v-r)*(v+r)).sum(1),0)
        # Symmetric Gaussian proposal remains mobile even at a simple node.
        y=x+rng.normal(size=x.shape)*(.063*np.sqrt(128/s.n))
        mh(y,s.ev(y),0.,1)
        if i>=0:
            X.append(x.copy())
    return np.stack(X,1),reverse,acc/count


def analyze(s,X,c):
    records=[]
    for a in X:
        z=s.ev(a,2)
        t=s.kinetic(z)
        g=q(z)
        w=1/(1+g/c)
        r=t-s.K*g
        np.testing.assert_allclose(w*r,w*(t+s.K*c)-s.K*c,atol=1.e-9)
        records.append(np.c_[w,t+z[:,4],t,r,g/c,r*(g>10*c),g>10*c])
    y=np.stack(records)
    w=y[:,:,0]
    m,t=w.shape
    names=["E","kinetic","balance","QoverC","tailBalance","tailMass"]
    v=y[:,:,1:]
    def ratio(mask):
        a=(w[:,:,None]*v)[mask].sum(1)
        b=w[mask].sum(1)[:,None]
        mean=a.sum(0)/b.sum()
        loo=(a.sum(0)-a)/(b.sum()-b)
        return mean,loo
    def diff(a,b):
        return a[0]-b[0],a[1]-b[1]
    full=ratio(np.s_[:,:])
    start=diff(ratio(np.s_[::2,:]),ratio(np.s_[1::2,:]))
    halves=diff(ratio(np.s_[:,:t//2]),ratio(np.s_[:,t//2:]))
    influence=w[:,:,None]*(v-full[0])/w.mean()
    lag,aut=_autocov(influence)
    blocks=np.stack([_blocks(influence,2**j) for j in range(2,t.bit_length()-1)])
    def summary(a):
        return np.stack([a[0],a[1].std(axis=0)*np.sqrt(len(a[1])-1)],axis=1)
    ans={}
    for k,name in enumerate(names):
        lrv=max(lag[k],1.e-15)
        ans[name]=dict(value=summary(full)[k],starts=summary(start)[k],halves=summary(halves)[k],
                       lagSE=np.sqrt(lrv/(m*t)),maxBlockSE=np.sqrt(blocks[:,k].max()/(m*t)),
                       influenceVariance=influence[:,:,k].var(),tau=aut["tau"][k],
                       influenceTail=np.quantile(abs(influence[:,:,k]),[.95,.99,.999,1]))
    return dict(stats=ans,autocorrelation=aut,tailCounts=(v[:,:,3]>10).sum(1),
                ratioQuantiles=np.quantile(v[:,:,3],[.5,.95,.99,.999,1]),
                meanWeight=w.mean(),maxRelativeWeight=w.max()/w.mean(),
                ESS=w.mean()**2/np.mean(w*w),chains=(w*v[:,:,0]).sum(1)/w.sum(1),
                motion=_motion(X,"umbrella")),y


def run(n,r,t,rep=0,count=3456,fit=None):
    key=label("G",n,r,"D") if fit is None else fit
    name="umbrella"+key+"t1"+str(t)+"s"+str(rep)
    if os.environ.get("HEG_REPLAY")!="1" and Path("grid/data/"+name+".json").exists():
        saved=json.loads(Path("grid/data/"+name+".json").read_text())
        assert saved["motion"]["minFrequency"]>.3 and saved["count"]==count
        return
    seed=1600000+10000*rep+2000*(n==128)+200*(r-30)+100*t+int(fit is not None)*50000
    c=n*(6. if rep==0 else 3.)
    cfg=dict(count=count,burn=1376,chains=12,steps=6,step=.081 if n==128 else .096)
    s=Gas(n,t,"gasP",key,r)
    start=time.monotonic()
    x,rev,accept=sample(s,seed,c,**cfg)
    print("draw",name,accept.mean(1),time.monotonic()-start,flush=True)
    res,y=analyze(s,x,c)
    seconds=time.monotonic()-start
    res.update(**cfg,n=n,rs=r,tw=t,fit=key,rep=rep,seed=seed,c=c,rev=rev,accept=accept,
               attempts=s.attempts,seconds=seconds,peakKiB=resource.getrusage(0).ru_maxrss)
    np.savez("work/grid/"+name+".npz",x=x,rows=y)
    save(name,res)
    print(name,"E / residual / tail",*[np.round(res["stats"][k]["value"],5)
          for k in ("E","balance","tailBalance")],res["ESS"],seconds,flush=True)
    assert res["motion"]["minFrequency"]>.3


if __name__=="__main__":
    if sys.argv[1]=="first":
        for t in (0,1):
            run(128,30,t)
    elif sys.argv[1]=="rest":
        for n,r,t in [(64,30,1),(64,33,0),(64,33,1),(128,31,0),(128,32,1),(128,33,0)]:
            run(n,r,t)
    else:
        assert sys.argv[1]=="cap"
        for t in (0,1):
            run(128,30,t,rep=1,fit="cap128")
