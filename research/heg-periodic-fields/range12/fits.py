# SPDX-License-Identifier: Apache-2.0
"""One frozen training split, matched axes and a joint damped metric."""
import json
import time
import resource
from pathlib import Path

import numpy as np

from coupled import S,BASIS,Coupled,DIR,CAP,err
from innerfit import midpoint,cov,scalar
from train import solve,OUTPUT,compact,sha,SD_MAX,RIDGE

FILES=['range12/fits.py','range12/coupled.py','range12/two.cpp','flex24/innerfit.py',
       'flex24/angular.cpp','flex24/angular.py','flex24/wide.py','flex24/train.py','flex24/onpath.py']


def read(path):
    return json.loads(path.read_bytes())


def config(p):
    prev=OUTPUT/f'inner{p}.json'
    old=read(prev)
    for j in old['jobs']:
        assert j['sha256']==sha(OUTPUT/(j['key']+'.json'))
    assert old['wide']==sha(OUTPUT/f'wide{p}.json') and old['scale']==S and old['cap']==CAP
    return dict(files={s:sha(Path(s)) for s in FILES},prior=sha(prev),phase=p,rs=31,n=128,
                damping=RIDGE,sdBound=SD_MAX,cap=CAP,scales=[1,S],jobs=old['jobs'])


def axis(metrics,forces,i,j):
    sl=slice(i,j)
    ms=[dict(G=m['G'][sl,sl],D=m['D'][sl],X=m['X'][:,sl],w=m['w']) for m in metrics]
    fs=[[dict(b=f['b'][sl],diff=f['diff'][:,sl],avg=f['avg'][sl]) for f in group] for group in forces]
    z=solve(ms,fs,j-i)
    z['w']=np.pad(z['w'],(i,len(metrics[0]['D'])-j))
    return z


def study(p):
    tick=time.monotonic()
    cfg=config(p)
    a=Coupled(128)
    metrics=[midpoint(a,p,t) for t in range(2)]
    print('metrics',p,time.monotonic()-tick,flush=True)
    forces=[]
    for i in (0,1):
        forces.append([])
        for t in (0,1):
            forces[-1].append(cov(a,p,i,t))
            print('force',i,t,time.monotonic()-tick,flush=True)
    assert [z['info'] for z in metrics+sum(forces,[])]==cfg['jobs']
    assert RIDGE==.03 and SD_MAX==.08
    k=a.axes
    fits={name:axis(metrics,forces,i,j) for name,(i,j) in zip(BASIS,[(0,k),(k,2*k),
                                (0,2*k),(0,len(a.labels))])}
    old=read(OUTPUT/f'inner{p}.json')
    diffs={}
    for key,value in old['fit'].items():
        val=fits['short'][key]
        if key=='w':
            val=val[k:2*k]
        diffs[key]=err(np.asarray(val),np.asarray(value),1.e-7)
    # Test the moment cross term separately in the two-dimensional subspace.
    G=np.mean([m['G'] for m in metrics],axis=0)
    W=np.stack([f['w'] for f in fits.values()])
    gram=W@G@W.T
    diag=np.diag(gram)
    predicted=np.array([s['unscaledPrice']*s['rate']**2 for s in fits.values()])
    np.testing.assert_allclose(diag,predicted,rtol=1.e-8,atol=1.e-9)
    assert np.all(diag>=0.)
    norm=np.sqrt(np.outer(diag,diag))
    corr=np.divide(gram,norm,out=np.zeros_like(gram),where=norm>0)
    scale=gram[1,0]/gram[0,0] if gram[0,0]>0 else 0.
    s=np.array([f['signal']*f['rate'] for f in fits.values()])
    slopes=np.array([[j['b'] for j in group] for group in forces]).mean(axis=1)@W.T
    residual=dict(proj=scale,price=gram[1,1]-scale*gram[1,0],
                  crossFitSignal=s[1]-scale*s[0],slopes=slopes[:,1]-scale*slopes[:,0])
    print(p,'prediction',[x['prediction'] for x in fits.values()],'corr',corr[0,1],
          'residual',residual,'recover',max(diffs.values()),flush=True)
    return dict(cfg=cfg,labels=a.labels,fits=fits,gram=gram,correlation=corr,scalar=scalar(forces),
                projected=residual,trainingSlopes=slopes,reproduce=diffs,seconds=time.monotonic()-tick,
                peakKiB=resource.getrusage(0).ru_maxrss)


def params(p):
    path=DIR/f'fit{p}.json'
    doc=read(path)
    assert doc['cfg']==config(p)
    return doc,sha(path)


def weights(p,n):
    d,_=params(p)
    a=Coupled(n)
    assert a.labels==d['labels']
    w=np.array([d['fits'][k]['w'] for k in BASIS])
    c=np.array([d['fits'][k]['offset'] for k in BASIS])*n/128
    return a,w,c


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for p in 'GC':
        path=DIR/f'fit{p}.json'
        if path.exists():
            params(p)
        else:
            compact(path,study(p))
