# SPDX-License-Identifier: Apache-2.0
"""Two denominators per signed card, paired kinetics and common time blocks."""
from pathlib import Path
import json
import numpy as np

KEYS='E T V B H halfK Egrad Bragg gain gainPrice weak0 price'.split()
CHECK='E T V B Bragg gain gainPrice weak0 price'.split()
def read(p):
    return json.loads(Path(p).read_bytes())
def write(p,v):
    with Path(p).open('x') as f:
        json.dump(v,f,separators=(',',':'),allow_nan=False,default=lambda x:x.tolist())
        f.write('\n')
def close(a,b):
    np.testing.assert_allclose(a,b,rtol=5e-10,atol=2e-8)
def ratio(x):
    w,a,t,b,r,z,h,c,p=x.transpose(-1,*range(x.ndim-1))
    assert np.all(w>0) and np.all(z>0)
    # h/z is the Local energy under reverse tilting, c/w the Shared price form.
    return np.stack([a,t,a-t,b,t-b,t-.5*b,a-b,r,h*w/z-a,h*w/z-c,a-c,p],-1)/w[...,None]
def total(m):
    return m.sum((0,1))
def jack(m):
    x=total(m)
    return ratio(x),ratio(x-m.sum(1))
def se(loo):
    return loo.std(0)*np.sqrt(len(loo)-1)
def influence(m):
    # Ratio first variations normalised for an average across all entries in m.
    mean=m.mean((0,1))
    x=m-mean
    w,z=mean[[0,5]]
    g=(x-x[...,0,None]*mean/w)/w
    _,a,t,b,r,_,_,c,p=np.moveaxis(g,-1,0)
    h=(x[...,6]-x[...,5]*(mean[6]/z))/z
    return np.stack([a,t,a-t,b,t-b,t-.5*b,a-b,r,h-a,h-c,a-c,p],-1)
def blockse(m):
    g=influence(m)
    n=g.shape[0]*g.shape[1]
    return g.std((0,1),ddof=1)/np.sqrt(n)
def rhat(x):
    y=np.concatenate(np.split(x,2,axis=1),axis=0)
    n=y.shape[1]
    a=y.var(axis=1,ddof=1).mean(0)
    b=y.mean(1).var(0,ddof=1)
    assert a.min()>0
    return np.sqrt(1-1/n+b/a)
def rows(y):
    w,e,t,b,old,u,p,br,_,_=y.transpose(2,0,1)
    z=w*np.exp(-2*u)
    return np.stack([w,w*e,w*t,w*b,w*br,z,z*old,w*(old+p),w*p],-1)
def blocks(y,card):
    assert y.shape==(8,card['count'],10) and card['count'] in (1024,4096)
    assert np.all(np.isfinite(y)) and y.dtype==np.float64
    x=rows(y)
    g=influence(x)
    frac=(g*g).max((0,1))/(g*g).sum((0,1))
    rh=rhat(g)
    m=x.reshape(8,-1,512,9).sum(axis=2)
    obj=dict(labels=KEYS,bank=card['bank'],chunks=m,squared=frac,rhat=rh,
             negative=np.count_nonzero(x[...,0]<0,axis=1))
    audit(obj,card)
    return obj
def contrast(m,k):
    # SE of a difference is a paired deletion over time, stratified by start.
    if k in ('mean','uniform','ordered'):
        v=m if k=='mean' else m[int(k=='ordered')::2]
        full,loo=jack(v)
        err=se(loo)
        block=blockse(v)
    elif k in ('time','uniformTime','orderedTime'):
        v=m if k=='time' else m[int(k=='orderedTime')::2]
        l,r=np.split(v,2,axis=1)
        a,c=jack(l)
        b,d=jack(r)
        full,loo=a-b,c-d
        err=se(loo)
        block=np.hypot(blockse(l),blockse(r))
    elif k=='start':
        l,r=m[::2],m[1::2]
        a,c=jack(l)
        b,d=jack(r)
        full,loo=a-b,np.concatenate([c-b,a-d])
        err=np.hypot(se(c),se(d))
        block=np.hypot(blockse(l),blockse(r))
    else:
        raise KeyError(k)
    return np.array([full,err,block,loo.min(0),loo.max(0)])
def audit(obj,card):
    assert obj['bank']==card['bank'] and obj['labels']==KEYS
    m=np.array(obj['chunks'])
    assert m.shape==(8,card['count']//512,9)
    for k,field in [('mean','value'),('start','start'),('time','time')]:
        vals=contrast(m,k)
        for item in CHECK:
            i=KEYS.index(item)
            close(vals[:2,i],card['stats'][item][field])
            if k=='mean':
                close(vals[2,i],card['stats'][item]['blocks']['512'])
                if item in card['influence']:
                    close(obj['squared'][i],card['influence'][item]['squareShare'])
    close(obj['rhat'][0],card['splitRhat']['E'])
def aggregate(items):
    # Each term comes from independent chains. Keep coefficients positive or negative.
    a=np.array([c for c,x in items])[:,None]
    z=np.stack([x for c,x in items])
    v=(a*z[:,0]).sum(0)
    errs=np.sqrt(((a[:,None,:]*z[:,1:3])**2).sum(0))
    move=a[:,None,:]*(z[:,3:]-z[:,:1])
    return np.vstack([v,errs,v+move.min((0,1)),v+move.max((0,1))])
def to_dict(panel):
    return {k:p for k,p in zip(KEYS,panel.T)}
def original():
    root=Path('dilation33/data')
    cards=[read(root/('directC1'+str(i)+'.json')) for i in (0,1)]
    for c in cards:
        key=c['key']
        with np.load(Path('work/dilation33')/(key+'.npz'),allow_pickle=False) as f:
            import hashlib
            assert hashlib.sha256((Path('work/dilation33')/(key+'.npz')).read_bytes()).hexdigest()==c['bank']
            assert json.loads(f['meta'].item())==c['cfg']
            data=blocks(f['rows'],c)
        write(Path('matched33')/(key+'short.json'),data)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    original()
