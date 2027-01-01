# SPDX-License-Identifier: Apache-2.0
"""Direct bridge from Shared to each bounded perturbation including its cross price."""
import resource
import time

import numpy as np
from paths import compact, read, sha, eq
from train_shape import inputs, load, change, step, OUT, OLD, K, mesh
from stats31 import summarize, pool, ratio_rows


def params(p):
    f=OUT/f'shape{p}.json'
    a=read(f)
    assert a['phase']==p and a['old']==step(p)[-1] and a['tag']==mesh().tag and a['cap']==1.
    r=a['step']
    return np.asarray(r['w']),r['offset'],sha(f)


def one(j,p,t,seen):
    tick=time.monotonic()
    b,m=inputs(p)
    u,center,_,_=step(p)
    r,c,tag=params(p)
    X,y,meta=load('L'+str(j),p,t,seen)
    a,e=y[:,:,0],y[:,:,1]
    vals=[]
    for x in X:
        f=change(b,x,u,center)
        h=change(m,x,r,c)
        A=f[:,2:]
        B=h[:,2:]
        eq(B.reshape(len(x),128,2).sum(1),0.,1.e-9)
        d=K*(A*A).sum(1)
        q=K*(B*B).sum(1)
        k=2*K*(A*B).sum(1)
        eq(d+q+k,K*((A+B)**2).sum(1),1.e-9)
        vals.append(np.c_[f[:,0],h[:,0],d,q,k])
    F,H,D,Q,C=np.array(vals).transpose(2,0,1)
    v=a*np.exp(2*F)
    w=v*np.exp(2*H)
    obs=dict(Response=ratio_rows(e+D,v),new=ratio_rows(e+D+Q+C,w),
             cross=ratio_rows(C,w),stepCost=ratio_rows(Q,w),
             order=ratio_rows(y[:,:,7],w),priorOrder=ratio_rows(y[:,:,7],v))
    form={k:{k:1} for k in obs}
    form.update(gain=dict(Response=1,new=-1),orderChange=dict(order=1,priorOrder=-1))
    z=summarize(obs,form)
    old=read(OLD/'screen.json')['records'][f'L{j}{p}1{t}']
    eq(z['stats']['Response']['value'],old['stats']['new']['value'])
    assert old['src']['bankSHA']==meta['bankSHA']
    d=z['weights']['new']
    fraction=d['ESS']/z['weights']['Response']['ESS']
    z.update(input=meta,model=tag,essRatio=fraction,
             overlap=bool(fraction>.5 and d['maxRelative']<100),
             quantiles=np.quantile(H,[0,.01,.5,.99,1]),seconds=time.monotonic()-tick,
             peakKiB=resource.getrusage(0).ru_maxrss)
    print(j,p,t,z['stats']['gain']['value'],fraction,round(z['seconds'],1),flush=True)
    return z


def collect(records):
    a=pool(records,list(next(iter(records.values()))['forms']))
    passed={}
    for p in 'GC':
        t=a['all']['gain'][p]
        keep=t['value'][0]>max(.03,3*t['value'][1],3*t['maxBlockSE'])
        keep &= all(r['overlap'] for k,r in records.items() if k[1]==p)
        keep &= all(m['gain'][p]['value'][0]>0 for m in a['batches'].values())
        passed[p]=bool(keep)
        print(p,'gain',t['value'],'largest block',t['maxBlockSE'],passed[p])
    return dict(summary=a,passed=passed,records={f'{j}{p}1{t}':z for (j,p,t),z in records.items()})


if __name__=='__main__':
    seen=set()
    for p in 'GC':
        for z in read(OUT/f'shape{p}.json')['inputs']:
            assert seen.isdisjoint(z['ids'])
            seen.update(z['ids'])
    results={}
    for j in (1,2):
        for p in 'GC':
            for t in (0,1):
                results[j,p,t]=one(j,p,t,seen)
    compact(OUT/'screen_shape.json',collect(results))
