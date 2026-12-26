"""Held-out changes on historical Z and independent fresh guided repeats."""
import sys,time,resource
import numpy as np
from stats31 import read,write,ratio_rows,summarize,pool
from report31 import load_arm,tag
from transfer import filename,K
from crossfit import original
from plane import data
from densities import Basis


def test(p,i,t):
    start=time.monotonic()
    parent=f"grid{p}128r31D"
    fit=read("step"+p)
    d=data(parent)
    step=np.array(fit['direction'])
    new=data("guide31"+p+"Cross")
    assert new['parent']==parent and new['params']==d['params']
    np.testing.assert_allclose(d['w']+fit['alpha']*step,new['w'],atol=1.e-14)
    if i=='Z':
        x,y=original(p,'Z',t)
        key=f'grid{p}128r31Z1{t}'
    else:
        key,_,x,y,_=load_arm(p,i,t)
    assert key not in fit["train"]
    b=Basis(128,**d['basis'])
    assert b.names==d["names"]
    w,e=y[:,:,0],y[:,:,1]
    items={'D':ratio_rows(e,w)}
    diag={}
    for fitname in (parent[:-1]+"Smooth","guide31"+p+"Pool","guide31"+p+"Cross"):
        other=data(fitname)
        for attr in ("n","rs","spin","basis","names","params","ceiling","inverseWidth"):
            assert other.get(attr)==d.get(attr),(fitname,attr)
    smooth=np.array(data(parent[:-1]+'Smooth')['w'])-d['w']
    pooled=np.array(data('guide31'+p+'Pool')['w'])-d['w']
    for name,delta in [('Smooth',smooth),('Pool',pooled),('Full',step)]:
        stats=[]
        for z in x:
            f=b.ev(z,delta)
            stats.append(np.c_[f[:,0],K*(f[:,2:]**2).sum(1)])
        u,v=np.stack(stats).transpose(2,0,1)
        for k,a in ([(name,1),('Cross',fit['alpha'])] if name=='Full' else [(name,1)]):
            rw=np.exp(2*a*(u-u.max()))
            items[k]=ratio_rows(e+a**2*v,w*rw)
            diag[k]=dict(fraction=rw.mean()**2/(rw*rw).mean(),maxRelative=rw.max()/rw.mean(),sd=a*u.std())
    forms={k:{k:1} for k in items}
    for k in ('Smooth','Pool','Full','Cross'):
        forms[k+'Gain']={'D':1,k:-1}
    for k in ('Smooth','Pool','Full'):
        forms['over'+k]={k:1,'Cross':-1}
    r=summarize(items,forms)
    if i!='Z':
        ref=read(filename(p,i,t))
        for field in ('D','PoolGain','SmoothGain'):
            np.testing.assert_allclose(r['stats'][field]['value'],ref['stats'][field]['value'],atol=1.e-7,rtol=0)
    r.update(key=key,overlap=diag,seconds=time.monotonic()-start,
             peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    write("cross"+tag(p,i,t),r)
    print(key,*[np.round(r['stats'][k]['value'],5) for k in ('CrossGain','overSmooth','overPool','overFull')],
          round(r['seconds'],2),flush=True)
    return r


def summary(reps):
    z={(i,p,t):read("cross"+tag(p,i,t)) for i in reps for p in 'GC' for t in range(2)}
    a=pool(z,list(next(iter(z.values()))['forms']))
    a.update(minOverlap=min(v['fraction'] for j in z.values() for v in j['overlap'].values()),
             minDelete=min(v['minDelete'] for j in z.values() for v in j['weights'].values()),
             minSigned=min(v['ESS'] for j in z.values() for v in j['weights'].values()))
    write('cross'+''.join(map(str,reps)),a)
    print(reps,'gains',*[a['all']['CrossGain'][p]['value'] for p in 'GC'],flush=True)


if __name__=='__main__':
    reps=[int(x) if x!='Z' else x for x in sys.argv[1:]]
    for i in reps:
        for p in 'GC':
            for t in (0,1):
                test(p,i,t)
    summary(reps)
