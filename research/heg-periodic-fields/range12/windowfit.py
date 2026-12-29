# SPDX-License-Identifier: Apache-2.0
"""Same solver and basis with preassigned cutoffs and damping."""
import argparse
import resource
import time
from pathlib import Path

import numpy as np

import train
from coupled import Coupled
from fits import params,midpoint,cov
from paths import DIR,read,eq,sha,compact
from innerdirect import State
from wide import Wide
from full import transform

CUTOFF=.65
SCALES=(54,63,72,84)
RIDGES={'low':.003,'base':.03}
SD=.16


class Window(Coupled):
    def __init__(self,n,s):
        super().__init__(n)
        assert s in SCALES
        self.s=s/100
        old=self.fn
        # Only replace argument 10 (the ratio). The other basis attributes
        # as well as the radial implementation are identical to the .72 test.
        def override(*args):
            assert len(args)==14 and args[10]==.72
            old(*args[:10],self.s,*args[11:])
        self.fn=override


def control(s):
    a=Window(128,s)
    rng=np.random.default_rng(81000000+s)
    x=State(128,'G',0).parent.guarded(rng,3)
    z=a(x,2)
    v=Wide(128)
    v.inv*=a.s
    v.cell/=a.s
    v.bg*=a.s**2
    test=v(x/a.s,2)
    test[:,:,2:]/=a.s
    test[:,:,1]/=a.s**2
    err=np.max(abs(z[:,597:1194]-test)/(1+abs(test)))
    assert err<3.e-8
    w=rng.normal(0.,.00025,(1,len(a.labels)))
    raw=a(x,2,w)
    np.testing.assert_allclose(raw,w@z,atol=2.e-7)
    val=transform(raw[:,0],1.,CUTOFF)
    h=.001
    d=np.eye(256).reshape(-1,128,2)
    y=(x[0]+np.vstack([q*h*d for q in (-2,-1,1,2)]))
    l,m,r,t=(CUTOFF*np.tanh((a(y)@w.T)/CUTOFF)).reshape(4,-1)
    g=(l-8*m+8*r-t)/(12*h)
    tr=(-l+16*m-30*val[0,0]+16*r-t).sum()/(12*h**2)
    rel=abs(tr-val[0,1])/(1+abs(val[0,1]))
    assert rel<3.e-5
    eq(g,val[0,2:],5.e-6)
    return dict(analytic=err,gradient=np.max(abs(g-val[0,2:])),trace=rel)


def fit(s,p):
    tick=time.monotonic()
    a=Window(128,s)
    prior,source=params(p)
    assert prior['labels']==a.labels
    metrics=[midpoint(a,p,t) for t in (0,1)]
    print('metrics',s,p,time.monotonic()-tick,flush=True)
    forces=[[cov(a,p,i,t) for t in (0,1)] for i in (0,1)]
    assert [j['info'] for j in metrics+sum(forces,[])]==prior['cfg']['jobs']
    assert (train.RIDGE,train.SD_MAX)==(.03,.08)
    sols={}
    settings=(train.RIDGE,train.SD_MAX)
    try:
        train.SD_MAX=SD
        for k,ridge in RIDGES.items():
            train.RIDGE=ridge
            z=train.solve(metrics,forces,len(a.labels))
            assert z['rate']>0
            sols[k]=z
    finally:
        train.RIDGE,train.SD_MAX=settings
    if s==72:
        for k in ['signal','signalSE','metricRange','unscaledPrice','unscaledSD']:
            eq(sols['base'][k],prior['fits']['mixed'][k])
        for k in ['w','offset']:
            eq(np.asarray(sols['base'][k])/sols['base']['rate'],
               np.asarray(prior['fits']['mixed'][k])/prior['fits']['mixed']['rate'])
    print('fit',s,p,[z['prediction'] for z in sols.values()],flush=True)
    return dict(fits=sols,source=source,s=s,phase=p,script=sha(Path(__file__)),seconds=time.monotonic()-tick,
                cap=CUTOFF,sd=SD,peakKiB=resource.getrusage(0).ru_maxrss)


def pack(n,p,s):
    file=DIR/f'windowFit{p}{s}.json'
    d=read(file)
    assert d['source']==params(p)[1] and d['script']==sha(Path(__file__))
    assert (d['s'],d['phase'],d['cap'],d['sd'])==(s,p,CUTOFF,SD)
    w=np.array([d['fits'][k]['w'] for k in RIDGES])
    offset=np.array([d['fits'][k]['offset'] for k in RIDGES])*n/128
    return Window(n,s),w,offset,sha(file)


def evaluate(bundle,x,rs):
    a,w,c,_=bundle
    points=x.reshape(-1,a.n,2)
    z=[]
    for j in range(0,len(points),256):
        u=a(points[j:j+256],1,w)
        v=np.tanh((u[:,:,0]-c)/CUTOFF)
        price=(u[:,:,2:]**2).sum(2)*(1-v*v)**2*(5.e5/(a.n*rs**2))
        z.append(np.stack([CUTOFF*v,price],axis=-1))
    return np.concatenate(z).reshape(*x.shape[:2],len(w),2)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('scale',type=int,nargs='*')
    opt=ap.parse_args()
    for s in opt.scale or SCALES:
        test=DIR/f'windowCheck{s}.json'
        if not test.exists():
            compact(test,control(s))
        for p in 'GC':
            file=DIR/f'windowFit{p}{s}.json'
            if not file.exists():
                compact(file,fit(s,p))
            pack(128,p,s)
