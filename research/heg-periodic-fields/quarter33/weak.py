# SPDX-License-Identifier: Apache-2.0
"""Descriptive follow-up of a raw half difference after the primary test."""
import argparse
import json
from pathlib import Path
import resource
import time
import numpy as np
from audit11 import OUT,compare,read,sha,write,close
from drift import se

K=5.e5/(128*33**2)
COLS=['H','lap','force','weak','cost','rough','tilt','power','raw','price']
# H is the capped log increment. lap and force are the two parts of
# K div( |Psi|^2 grad H ) / |Psi|^2, with the endpoint product for C.
# rough is the squared-weight mass, available as a descriptive control.


def capture(base):
    from screen_shape import inputs,params,change
    _,b=inputs('C')
    u,c,h=params('C')
    paths=['shape1/work/shape33/batch1','shape2/work/shape33/batch2','strong/work/pulse33/fresh',
           'quarter1/work/quarter33/fresh','quarter2/work/quarter33/fresh']
    entries=read(OUT/'parts2.json')['inputs']
    assert len(entries)==len(paths)
    jobs=[]
    for name,d in zip(paths,entries):
        start=time.monotonic()
        f=base/name/'C11.npz'
        r=read(d['card'])
        assert r['bank']==sha(f) and r['cfg']['models'][-1]==h
        with np.load(f,allow_pickle=False) as z:
            assert json.loads(z['meta'].item())==r['cfg']
            x,y=z['x'],z['rows']
        w,e,_,_,old,H,price,br,_,_=y.transpose(2,0,1)
        t=np.empty_like(w)
        maxerr=np.zeros(2)
        for i,chain in enumerate(x):
            z=change(b,chain,u,c)
            q=K*(z[:,2:]**2).sum(1)
            maxerr=np.maximum(maxerr,[abs(H[i]-z[:,0]).max(),abs(q-price[i]).max()])
            t[i]=K*z[:,1]
        assert maxerr.max()<1.e-8
        # Integrated weak identity. The applied score product is inferred
        # by subtraction. It is not an independent finite-difference test.
        weak=old+price-e
        v=w*np.exp(-2*H)
        data=np.stack([w*H,w*t,w*(weak-t),w*weak,w*price,w*w,v,w*br,w*e,w*(old+price),
                       w,v*old],axis=2)
        m=data.reshape(8,-1,512,data.shape[-1]).sum(2)
        elapsed=time.monotonic()-start
        jobs.append(dict(card=d['card'],digest=d['sha'],chunks=m,maxError=maxerr,seconds=elapsed,
                         peakKiB=resource.getrusage(0).ru_maxrss))
        print(name,elapsed,maxerr,flush=True)
    write(OUT/'weakBlocks.json',dict(labels=COLS,model=h,source=sha(Path(__file__)),jobs=jobs))


def stats(m):
    def ratio(u):
        a=u.sum(1)
        z=a.sum(0)
        x=np.vstack([z,z-a])
        den=x[:,-2,None]
        v=x[:,COLS.index('tilt')]
        assert den.min()>0 and v.min()>0
        y=x[:,:-2]/den
        y[:,-2:]=x[:,-1,None]/v[:,None]-y[:,-2:]
        close(y[:,1]+y[:,2],y[:,3])
        close(y[:,-2]-y[:,-1],y[:,3])
        return y
    a,b=np.split(m,2,axis=1)
    return ratio(m),ratio(a)-ratio(b)


def replay():
    data=read(OUT/'weakBlocks.json')
    assert data['labels']==COLS and data['source']==sha(Path(__file__))
    jobs=data['jobs']
    def analyze(arr):
        raw=[]
        anchors=[]
        for job in arr:
            d=read(job['card'])
            assert sha(Path(job['card']))==job['digest'] and data['model']==d['cfg']['models'][-1]
            vals=stats(np.array(job['chunks']))
            for f,m in zip(('value','time'),vals):
                for k,col in [('raw','gain'),('price','gainPrice'),('weak','weak0'),('cost','price')]:
                    v=m[:,COLS.index(k)]
                    close([v[0],se(v[1:])],
                          [(-1 if k=='weak' else 1)*d['stats'][col][f][0],d['stats'][col][f][1]])
            raw.append(vals)
            anchors.append(np.array(d['anchor']['time']))
        def combine(a):
            return np.array([a[:,0].mean(0),np.linalg.norm([se(t[1:]) for t in a],axis=0)/len(a)]).T
        z=np.array(raw)
        a=np.array(anchors)
        alt=np.stack([a[:,0].mean(0),np.linalg.norm(a[:,1],axis=0)/len(a)],axis=1)
        r={name:dict(zip(COLS,combine(z[:,q]))) for q,name in enumerate(('mean','time'))}
        r['anchorTimeChange']=dict(zip(d['anchor']['quantities'],alt))
        return r
    z={name:analyze(g) for name,g in [('original',jobs[:2]),('strong',jobs[2:3]),('fresh',jobs[3:]),
                                      ('all',jobs)]}
    for k,x in z.items():
        print(k,'time',*[np.round(x['time'][c],6) for c in ['raw','price','lap','force','weak']])
    return z


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--root',type=Path)
    args=arg.parse_args()
    out=OUT/'weak.json'
    if args.root:
        capture(args.root)
        write(out,replay())
    else:
        compare(replay(),read(out))
