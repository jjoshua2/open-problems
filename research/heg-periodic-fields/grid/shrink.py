"""Test density-coefficient averaging at fixed D nodes by signed integration by parts."""
import numpy as np
import sys, time, resource
import os
from pathlib import Path
from scipy.optimize import minimize
from plane import data, out, bank
from initial import label
from densities import Basis
from verify import save
from report import read
from fit2 import estimate


def path(p,n,r):
    models=[data(label(p,n,r,t)) for t in "ABCD"]
    d=models[-1]
    assert all(d["names"]==m["names"] for m in models)
    pair=np.array([k.startswith("pair") for k in d["names"]])
    delta=np.mean([m["w"] for m in models],axis=0)-d["w"]
    return d,np.array([delta*pair,delta*~pair])


def extract(key,delta):
    j=data(key)
    d=data(j["fit"])
    assert j["valid"] and d["n"]==j["n"]
    b=Basis(d["n"],**d["basis"])
    assert b.names==d["names"]
    x,y=bank("day/"+key)
    k=5.e5/(j["rs"]**2*j["n"])
    terms=[]
    for z in x:
        u,v=[b.ev(z,w) for w in delta]
        dot=lambda a,b:k*np.einsum("ij,ij->i",a[:,2:],b[:,2:])
        terms.append(np.stack([u[:,0],v[:,0],dot(u,u),dot(v,v),dot(u,v)],axis=1))
    return y,np.array(terms)


def objective(rows, a):
    y,m=rows
    u,v,p,q,t=m.transpose(2,0,1)
    f=u*a[0]+v*a[1]
    h=p*a[0]**2+q*a[1]**2+2*t*a[0]*a[1]
    w=y[:,:,0]
    e=y[:,:,1]
    wi=w*np.exp(2*(f-f.max()))
    def avg(w,x):
        top=(w*x).sum(1)
        bot=w.sum(1)
        assert bot.sum()>0 and np.min(bot.sum()-bot)>0
        return np.r_[top.sum()/bot.sum(),(top.sum()-top)/(bot.sum()-bot)]
    return avg(w,e)-avg(wi,e+h)


def diagnostic(rows,a):
    y,m=rows
    f=m[:,:,:2]@a
    w=y[:,:,0]
    u=np.exp(2*(f-f.max()))
    gain=objective(rows,a)
    return dict(gain=[gain[0],gain[1:].std()*np.sqrt(len(w)-1)],
                sd=f.std(),ESS=u.mean()**2/(u*u).mean(),max=u.max()/u.mean(),
                minDeleteMass=1-(w*u).sum(1).max()/(w*u).sum(),
                signed=(w*u).mean()**2/np.mean((w*u)**2),
                tail=np.max(abs(w*u/(w*u).mean())))


def result(banks,a):
    s=[diagnostic(t,a) for t in banks]
    v,e=np.array([z["gain"] for z in s]).T
    return dict(gain=[v.mean(),np.linalg.norm(e)/2],twists=s)


def run(p,n,r):
    start=time.monotonic()
    d,delta=path(p,n,r)
    # Factor 0 reproduces D exactly. Factor 1 uses a uniform path average.
    # Up to 1.5 allows a modest extension towards earlier iterates.
    def samples(stage):
        return [extract(label(p,n,r,stage)+t,delta) for t in ("10","11")]
    training=samples("T")
    assert all(np.max(abs(objective(b,np.zeros(2))))<1.e-8 for b in training)
    avg=np.ones(2)
    def loss(a):
        return -sum(objective(t,a)[0] for t in training)/2+.02*np.sum(a*a)
    opt=minimize(loss,.5*avg,bounds=[(0.,1.5)]*2,method="L-BFGS-B",
                 options=dict(eps=2.e-5,ftol=1.e-9))
    a=opt.x
    selected=result(training,a)
    while min(t["ESS"] for t in selected["twists"])<.8:
        a=a*.5
        selected=result(training,a)
    tag=label(p,n,r,"Smooth")
    model={k:d[k] for k in ("n","rs","basis","names","params","spin","ceiling","inverseWidth") if k in d}
    model.update(parent=label(p,n,r,"D"),w=d["w"]+a@delta,coefficients=a,
                 train=[label(p,n,r,"T")+t for t in ("10","11")])
    out(tag,model)
    # No U draws enter the step. Keep the fixed uniform rule even when it loses.
    test=samples("U")
    info=dict(phase=p,n=n,rs=r,tag=tag,coefficients=a,fitOK=bool(opt.success),
              message=str(opt.message),training=selected,holdout=result(test,a),
              uniform=result(test,avg),seconds=time.monotonic()-start,
              peakKiB=resource.getrusage(0).ru_maxrss)
    print(tag,a,info["fitOK"],"T/U/uniform",*[np.round(info[k]["gain"],4)
          for k in ("training","holdout","uniform")],flush=True)
    save(tag,info)


if __name__=="__main__":
    for n in (64,128):
        for r in range(30,34):
            for p in "GC":
                if os.environ.get("HEG_REPLAY")=="1" or not Path("grid/data/"+label(p,n,r,"Smooth")+".json").exists():
                    run(p,n,r)
