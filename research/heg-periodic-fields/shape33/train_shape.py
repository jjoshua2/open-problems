# SPDX-License-Identifier: Apache-2.0
"""Fit off-star shape amplitudes after projecting out the old density span."""
from pathlib import Path
import os
import json
import time
import resource

import numpy as np

from mesh33 import mesh,merge
from crossfit import Values
from gram import gram
from fit import state,load,solve,K
from screen import change,step
from paths import eq,sha,read,compact

OUT=Path('shape33')
OLD=Path('response33')
NMET=48


def inputs(p):
    b=mesh()
    v=state(p,0).parent.basis
    assert b.tag==read(OUT/'geometry.json')['128']['tag']
    return v,merge(v,b)


def metric(p,t,b,s,v,seen):
    X,y,meta=load('S3',p,t,seen)
    idx=((np.arange(NMET)+.5)*X.shape[1]/NMET).astype(int)
    x=X[:,idx].reshape(-1,128,2)
    w,c,_,digest=step(p)
    a=y[:,idx,0].ravel()*np.exp(2*change(b,x,w,c)[:,0])
    assert a.sum()>0
    values=v(x)
    G=np.zeros((values.shape[1],)*2)
    absG=np.zeros_like(G)
    err=0.
    for l in range(0,len(x),16):
        z=s.ev(x[l:l+16])
        err=max(err,np.max(abs(values[l:l+len(z)]-z[:,:,0])))
        q=a[l:l+len(z)]
        for sign in (1.,-1.):
            mask=q*sign>0
            if mask.any():
                part=gram(z[mask,:,2:]*np.sqrt(abs(q[mask]))[:,None,None])
                G+=sign*part
                absG+=part
    assert err<1.e-9
    meta.update(metricDraws=len(x),metricSign=a.sum()/abs(a).sum(),featureErr=err,digest=digest)
    return K*G/a.sum(),K*absG/abs(a).sum(),values,a,meta


def response(j,p,t,seen):
    key=f'{p}1{t}'
    stem=OLD/f'batch{j}'/key
    d=read(stem.with_suffix('.json'))
    path=Path(os.environ['SERIES33'])/f'response{j}'/'work'/stem.with_suffix('.npz')
    assert d['bank']==sha(path)
    c=d['cfg']
    assert c['models']==state(p,t).models+[step(p)[-1]]
    assert (c['n'],c['rs'],c['tw'],c['phase'],c['arm'])==(128,33,t,p,'densityResponse')
    with np.load(path,allow_pickle=False) as z:
        assert c==json.loads(z['meta'].item())
        X,y=z['x'],z['rows']
    assert X.shape==(8,8192,128,2) and y.shape==(8,8192,10)
    for z in [X,y]:
        assert z.dtype==np.float64 and np.isfinite(z).all()
    ids=d['motion']['chainIDs']+[v for v in (c['seed'],c['shift']) if v is not None]
    assert len(set(ids))==len(ids) and seen.isdisjoint(ids)
    seen.update(ids)
    return X,y,dict(card=str(stem)+'.json',bank=d['bank'],ids=ids,E=d['stats']['E']['value'])


def force(j,p,t,v,H,base,seen):
    X,y,meta=response(j,p,t,seen)
    w=y[:,:,0]
    E=meta['E'][0]
    assert (w.sum()-w.sum(1)).min()>0
    eq((w*y[:,:,1]).sum()/w.sum(),E)
    h=w*(y[:,:,1]-E)
    part=np.stack([np.stack((u,b))@(v(x)-base) for x,u,b in zip(X,w,h)])@H
    def leaves(m):
        return np.vstack((m.sum(0),m.sum(0)-m))
    W,P=[leaves(a.sum(1,keepdims=True)) for a in (w,h)]
    f=(leaves(part[:,1])-leaves(part[:,0])*P/W)/W
    return f,meta


def projection(A,d):
    diag=np.sqrt(A.diagonal())
    assert np.all(diag>0)
    corr=A/np.outer(diag,diag)
    low=np.linalg.eigvalsh(corr[:d,:d])[0]
    assert low>1.e-8
    coef=np.linalg.solve(corr[:d,:d],corr[:d,d:])/diag[:d,None]*diag[None,d:]
    H=np.vstack((-coef,np.eye(len(A)-d)))
    a=A[:d]@H
    metric=H.T@A@H
    residual=(abs(a)/np.outer(diag[:d],np.sqrt(metric.diagonal()))).max()
    assert residual<1.e-8
    norm=np.sqrt(metric.diagonal())
    lo,hi=np.linalg.eigvalsh(metric/np.outer(norm,norm))[[0,-1]]
    assert lo>1.e-8
    return H,dict(oldMin=low,residualEigen=[lo,hi],orthogonality=residual,
                  normRetention=np.quantile(metric.diagonal()/A.diagonal()[d:],[0,.5,1]))


def fit_shape(p,seen):
    tick=time.monotonic()
    b,s=inputs(p)
    v=Values(s)
    m=[metric(p,t,b,s,v,seen) for t in (0,1)]
    G,A=[np.mean([a[i] for a in m],axis=0) for i in (0,1)]
    H,a=projection(A,len(b.names))
    print(p,a,flush=True)
    signed=H.T@G@H
    diag=(H.T@A@H).diagonal()
    O=[(None,None,r[2]@H,r[3],None) for r in m]
    F,meta={},[z[-1] for z in m]
    for j in (1,2):
        for t in (0,1):
            F[j-1,t],r=force(j,p,t,v,H,m[t][2].mean(0),seen)
            meta.append(r)
            print(p,j,t,round(time.monotonic()-tick,1),flush=True)
    field=solve(F,signed,diag,O,np.ones(len(diag),dtype=bool))
    w=H@field.pop('w')
    eq(w@G@w,field['price'])
    field['w']=w
    print(p,{k:v for k,v in field.items() if k!='w'},flush=True)
    compact(OUT/f'shape{p}.json',dict(step=field,tag=mesh().tag,inputs=meta,metricPerChain=NMET,
              cap=1.,phase=p,projection=a,old=step(p)[-1],seconds=time.monotonic()-tick,
              peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=='__main__':
    seen=set()
    for p in 'GC':
        fit_shape(p,seen)
