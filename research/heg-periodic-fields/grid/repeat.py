"""Independent direct checks for 128/30 and paired confirmation of every Smooth state."""
import sys,time,resource
import numpy as np
from campaign import config,generate
from plane import bank,data
from initial import label
from shrink import extract,path,result
from report import readout
from verify import save
from joint2 import trial


def direct():
    for p in "GC":
        for t in range(2):
            c=config(p,128,30,t,"T")
            c.update(fit=label(p,128,30,"Smooth"),name=label(p,128,30,"F")+"1"+str(t),
                     seed=c["seed"]+800000,step=.95*c["step"])
            generate(c)
    save("direct128r30F",readout(128,30,"F"))


def check(p,n,r):
    tag=label(p,n,r,"Smooth")
    model=data(tag)
    d,delta=path(p,n,r)
    a=np.array(model["coefficients"])
    assert model["params"]==d["params"]
    np.testing.assert_array_equal(model["w"],d["w"]+a@delta)
    keys=[label(p,n,r,"V")+t for t in ("10","11")]
    banks=[extract(key,delta) for key in keys]
    gains=result(banks,a)
    uniform=result(banks,np.ones(2))
    stats=[]
    for key,(y,m) in zip(keys,banks):
        cfg=data(key)
        assert cfg["fit"]==model["parent"] and key not in model["train"]
        x=bank("day/"+key)[0][0,:12]
        q,u=trial(cfg,cfg["fit"]),trial(cfg,tag)
        z=q.ev(x,2)
        v=u.ev(x,2)
        assert (z[:,1]==v[:,1]).all()
        step=m[:,:,:2]@a
        cost=m[:,:,2]*a[0]**2+m[:,:,3]*a[1]**2+2*m[:,:,4]*a.prod()
        np.testing.assert_allclose(v[:,0]-z[:,0],step[0,:12],rtol=0.,atol=1e-9)
        np.testing.assert_allclose(q.K*((v[:,5:]-z[:,5:])**2).sum(1),cost[0,:12],atol=1e-9)
        w=y[:,:,0]*np.exp(2*(step-step.max()))
        num=(w*(y[:,:,1]+cost)).sum(1)
        den=w.sum(1)
        assert den.sum()>0 and np.min(den.sum()-den)>0
        loo=(num.sum()-num)/(den.sum()-den)
        stats.append([num.sum()/den.sum(),loo.std()*np.sqrt(len(w)-1)])
    e,err=np.array(stats).T
    ans=dict(tag=tag,keys=keys,paired=gains,uniform=uniform,shiftedByTwist=stats,
             shifted=[e.mean(),np.linalg.norm(err)/2])
    print(tag,"repeat",np.round(gains["gain"],4),np.round(ans["shifted"],4),flush=True)
    return ans


def repeat():
    start=time.monotonic()
    info={}
    for n in (128,64):
        for r in range(30,34):
            for p in "GC":
                info[label(p,n,r,"Smooth")]=check(p,n,r)
    info.update(seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    save("smoothRepeat",info)


if __name__=="__main__":
    (direct if sys.argv[1]=="direct" else repeat)()
