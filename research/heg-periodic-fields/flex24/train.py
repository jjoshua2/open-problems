# SPDX-License-Identifier: Apache-2.0
"""Train bounded local moment Jastrows on the frozen Flex trial."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import resource

import numpy as np

from angular import Angular, CAP, TYPES
from fresh import MODELS
from uncertainty import _motion

OUTPUT=Path('flex24/data')
WORK=Path('work/flex24')
K=5.e5/(128*31**2)
RIDGE=.03
SD_MAX=.08


def compact(path,obj):
    raw=json.dumps(obj,separators=(',',':'),allow_nan=False,default=lambda v:v.tolist())+'\n'
    with path.open('x') as f:
        f.write(raw)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(phase,stage,tw):
    model=f'mx{phase}flex'
    stem=f'mx{phase}128r31A{stage}1{tw}'
    mc=Path('motion/data',stem+'.json')
    stat=mc.with_name('stats_'+mc.name)
    day=Path('day/data',mc.name)
    meta,j,s=[json.loads(p.read_bytes()) for p in (day,mc,stat)]
    assert j['status']=='complete' and j['cfg']['sha']==MODELS[phase]
    assert s['key']==stem and s['model']==model and s['modelSHA256']==MODELS[phase]
    assert meta['fit']==model and meta['name']==stem and meta['valid']
    assert (meta['n'],meta['rs'],meta['tw'],meta['chainCount'])==(128,31,tw,12)
    assert meta['count']==(2048 if stage<3 else 8192)
    assert bool(meta.get('mala'))==(stage in (2,5,8))
    assert sha(Path('day/data',model+'.json'))==MODELS[phase]
    seed=30101100+10000*stage+10*(phase=='C')+tw
    streams=[seed+k for k in ((0,5000000,7100000) if phase=='C' else (0,))]
    assert meta['seed']==seed and streams==s['streams']
    with np.load(Path('work/day',stem+'.npz'),allow_pickle=False) as f:
        x,y=f['x'],f['rows']
    shape=(12,meta['count'])
    assert x.shape==shape+(128,2) and y.shape==shape+(8,)
    assert x.dtype==y.dtype==np.float64 and np.isfinite(y).all()
    assert _motion(x,stem)==s['motion']
    ordinary=y[:,:,:4]
    if phase=='C':
        with np.load(Path('work/grid','shift'+stem+'.npz'),allow_pickle=False) as f:
            z=f['rows']
        assert z.shape==y.shape and z.dtype==y.dtype and np.isfinite(z).all()
        np.testing.assert_array_equal(y[:,:,4:],z[:,:,4:])
        assert np.max(abs(z[:,:,0]))<1/.35+1.e-8
        bounded=z[:,:,:4]
    else:
        assert np.all(y[:,:,0]==1)
        bounded=ordinary
    for key,h in (('E',ordinary),('bounded',bounded)):
        w,e=h[:,:,0],h[:,:,1]
        assert w.mean()>0
        np.testing.assert_allclose(np.average(e,weights=w),s['stats'][key]['value'][0],atol=1.e-7,rtol=0)
    return x,ordinary,bounded,dict(key=stem,model=MODELS[phase],manifest=sha(mc),
                                stats=sha(stat),day=sha(day),streams=streams,ids=s['motion']['chainIDs'])


def register(info,seen):
    items=[*info['ids'],*info['streams']]
    assert len(set(items))==len(items) and seen.isdisjoint(items)
    seen.update(items)


def metric(phase,a,stage,tw):
    x,_,z,info=load(phase,stage,tw)
    # 16 midpoints from each of 12 chains. No thinning in the force samples.
    idx=(2*np.arange(16)+1)*x.shape[1]//32
    x=x[:,idx].reshape(-1,128,2)
    w=z[:,idx,0].ravel()
    assert w.mean()>0
    f=[]; G=0.; diag=0.
    for offset in range(0,len(x),24):
        sl=slice(offset,offset+24)
        v=a(x[sl],order=1)
        f.append(v[:,:,0])
        grad=v[:,:,2:].transpose(0,2,1).copy()
        weighted=w[sl,None,None]*grad
        G=G+weighted.reshape(-1,len(a.labels)).T @ grad.reshape(-1,len(a.labels))
        diag=diag+np.einsum('ijk,ijk->k',abs(w[sl,None,None])*grad,grad)
    G*=K/w.sum()
    diag*=K/abs(w).sum()
    return dict(G=G,D=diag,X=np.concatenate(f),w=w,info=info)


def force(phase,a,stage,tw):
    x,_,z,info=load(phase,stage,tw)
    x=x.reshape(-1,128,2)
    w=z[:,:,0].ravel()
    e=z[:,:,1].ravel()+30956.
    chunk=2048
    m,t=z.shape[:2]
    size=len(a.labels)
    totals=np.zeros((m,2*size+2))
    for i in range(m):
        for j in range(i*t,(i+1)*t,chunk):
            sl=slice(j,min(j+chunk,(i+1)*t))
            values=a(x[sl])
            u=w[sl]
            ue=u*e[sl]
            totals[i]+=np.r_[u.sum(),ue.sum(),u@values,ue@values]
    def moments(q):
        assert (q[...,0]>0).all()
        d=q/q[...,0,None]
        mean=d[...,2:2+size]
        return mean,d[...,2+size:]-d[...,1,None]*mean
    avg,b=moments(totals.sum(0))
    _,leave=moments(totals.sum(0)-totals)
    return dict(b=b,avg=avg,diff=(leave-leave.mean(0))*np.sqrt((m-1)/m),info=info)


def solve(metrics,forces,k):
    sel=slice(0,k)
    price=np.mean([j['G'][sel,sel] for j in metrics],axis=0)
    price=(price+price.T)/2
    scale=np.sqrt(np.mean([j['D'][sel] for j in metrics],axis=0))
    assert scale.min()>0
    A=price/np.outer(scale,scale)
    spectrum=np.linalg.eigvalsh(A)
    damp=RIDGE+max(0.,-spectrum[0])
    def R(b):
        return np.linalg.solve(A+np.eye(k)*damp,b/scale)/scale
    F=np.array([np.mean([j['b'][sel] for j in group],axis=0) for group in forces])
    directions=[R(f) for f in F]
    signal=F[0]@directions[1]
    np.testing.assert_allclose(signal,F[1]@directions[0],atol=1.e-9)
    sigse=np.sqrt(sum(np.linalg.norm(j['diff'][:,sel]@directions[1-h])**2/len(group)**2
                       for h,group in enumerate(forces) for j in group))
    d=-R(F.mean(0))
    cost=d@price@d
    sd=0.
    for j in metrics:
        t=j['X'][:,sel]@d
        for w in (j['w'],abs(j['w'])):
            sd=max(sd,np.sqrt(max(0.,np.average((t-np.average(t,weights=w))**2,weights=w))))
    rate=min(1.,signal/cost,SD_MAX/max(sd,1.e-15)) if cost>0 and signal>0 else 0.
    center=np.mean([j['avg'][sel] for group in forces for j in group],axis=0)
    delta=rate*d
    return dict(w=np.pad(delta,(0,len(metrics[0]['D'])-k)),offset=center@delta,
                count=k,signal=signal,signalSE=sigse,unscaledPrice=cost,
                unscaledSD=sd,rate=rate,damping=damp,metricRange=spectrum[[0,-1]],
                prediction=2*rate*signal-rate**2*cost,naivePrediction=-2*F.mean(0)@delta-rate**2*cost)


def train(p):
    start=time.monotonic()
    a=Angular(128)
    metrics=[metric(p,a,i,t) for i in range(3) for t in (0,1)]
    mid=time.monotonic()
    print('metric',p,mid-start,flush=True)
    forces=[]
    for i in (3,4):
        forces.append([])
        for t in (0,1):
            forces[-1].append(force(p,a,i,t))
            print('force',p,i,t,time.monotonic()-mid,flush=True)
    seen=set()
    jobs=[j['info'] for j in metrics+sum(forces,[])]
    for j in jobs:
        register(j,seen)
    fitted={name:solve(metrics,forces,a.end[name]) for name in TYPES}
    result=dict(n=128,rs=31,spin='gasP' if p=='G' else 'polar',parent=f'mx{p}flex',
                digest=MODELS[p],metric='A0-A2',forces='A3-A4',jobs=jobs,
                labels=a.labels,cap=CAP,ridge=RIDGE,sdMax=SD_MAX,**fitted,
                metricSeconds=mid-start,seconds=time.monotonic()-start,
                peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUTPUT/f'angular{p}.json',result)
    print('fitted',p,[fitted[k]['prediction'] for k in TYPES],flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=['G','C'])
    train(parser.parse_args().phase)
