# SPDX-License-Identifier: Apache-2.0
"""Independent residual forces after conditioning on the three angular layers."""
import json
import os
from pathlib import Path
import resource
import time

import numpy as np

from crossfit import Values
from fresh128 import Shared
from freshC import CrystalHalf
from gram import gram
from paths import compact, eq, read, sha

OUT = Path('response33')
K = 5.e5/(128*33**2)
CAP = 1.
RIDGE = .05
LIMIT = .15
N_METRIC = 48


def state(p,t):
    assert p in ('G','C')
    return (Shared if p=='G' else CrystalHalf)(t)


def origins(group):
    if group == 'M':
        return Path('dilation33/data'), Path('work/dilation33')
    if group in ('S1','S2','S3'):
        return (Path('matched33')/('batch'+group[1]),
                Path(os.environ['SERIES33'])/('batch'+group[1])/'work/dilation33')
    assert group in ('L1','L2')
    sub = 'batch'+group[1]
    return (Path('long33')/sub, Path(os.environ['LONG33'])/('long'+group[1])/'work/long33'/sub)


def load(group,p,t,seen):
    q,r = origins(group)
    stem = ('fresh128G1' if p=='G' else 'directC1')+str(t)
    card = q/(stem+'.json')
    d = read(card)
    path = r/(stem+'.npz')
    assert sha(path)==d['bank']
    with np.load(path,allow_pickle=False) as z:
        cfg = json.loads(z['meta'].item())
        assert cfg==d['cfg']
        x,y = z['x'],z['rows']
    assert (cfg['phase'],cfg['tw'],cfg['n'],cfg['rs'])==(p,t,128,33)
    assert cfg['models']==state(p,t).models and cfg['guide'] and not cfg['smoke']
    assert x.shape==(8,cfg['count'],128,2) and y.shape==(8,cfg['count'],10)
    for a in (x,y):
        assert a.dtype==np.float64 and np.isfinite(a).all()
    w = y[:,:,0]
    assert (w.sum()-w.sum(1)).min()>0
    eq((w*y[:,:,1]).sum()/w.sum(),d['stats']['E']['value'][0])
    ids = d['motion']['chainIDs']+[v for v in (cfg['seed'],cfg['shift']) if v is not None]
    assert len(set(ids))==len(ids) and seen.isdisjoint(ids)
    seen.update(ids)
    meta = dict(group=group,file=str(card),cardSHA=sha(card),bankSHA=d['bank'],ids=ids,
                meanSign=w.sum()/abs(w).sum(),ess=w.mean()**2/(w*w).mean(),
                energy=d['stats']['E']['value'],count=w.size)
    return x,y,meta


def metric(p,t,values,seen):
    x,y,src = load('M',p,t,seen)
    idx = ((np.arange(N_METRIC)+.5)*x.shape[1]/N_METRIC).astype(int)
    w = y[:,idx,0].ravel()
    x = x[:,idx].reshape(-1,128,2)
    O = values(x)
    G = np.zeros((O.shape[1],)*2)
    scale = np.zeros(O.shape[1])
    error = 0.
    for i in range(0,len(x),24):
        z = values.b.ev(x[i:i+24])
        error = max(error,np.max(abs(z[:,:,0]-O[i:i+len(z)])))
        u = w[i:i+len(z)]
        for sign in (1.,-1.):
            mask = u*sign>0
            if mask.any():
                g = z[mask,:,2:]*np.sqrt(abs(u[mask]))[:,None,None]
                part = gram(g)
                G += sign*part
                scale += part.diagonal()
    assert error < 1.e-9 and w.sum()>0
    src.update(metricCount=len(x),error=error,metricSign=w.sum()/abs(w).sum())
    return K*G/w.sum(),K*scale/abs(w).sum(),O,w,src


def forces(j,p,t,v,center,seen):
    X,y,src = load(j,p,t,seen)
    w = y[:,:,0]
    h = w*(y[:,:,1]-src['energy'][0])
    moments = np.stack([np.stack((u,b))@(v(x)-center) for x,u,b in zip(X,w,h)])
    def leaves(a):
        return np.vstack((a.sum(0,keepdims=True),a.sum(0)-a))
    W,H = [leaves(a.sum(1,keepdims=True)) for a in (w,h)]
    f = (leaves(moments[:,1])-leaves(moments[:,0])*H/W)/W
    assert np.isfinite(f).all()
    return f,src


def solve(F,G,diag,m,keep):
    norm = np.sqrt(diag[keep])
    A = G[np.ix_(keep,keep)]/np.outer(norm,norm)
    low = np.linalg.eigvalsh(A)[0]
    ridge = RIDGE+max(-low,0.)
    R = A+ridge*np.eye(len(A))
    means = np.stack([.5*(F[j,0][0]+F[j,1][0]) for j in range(2)])[:,keep]
    steps = -np.linalg.solve(R,(means/norm).T).T/norm
    score = -means@steps.T
    eq(score,score.T)
    off = (score[1,0]+score[0,1])/2
    var = 0.
    for (j,_),f in F.items():
        delta = -.5*(f[1:,keep]-f[0,keep])@steps[1-j]
        var += (len(delta)-1)*delta.var()
    d = np.zeros(len(G))
    d[keep] = steps.mean(0)
    cost = d@G@d
    offsets,sd = [],0.
    for _,_,O,w,_ in m:
        a = O@d
        u = abs(w)/abs(w).sum()
        offsets.append(u@a)
        sd = max(sd,a.std(),np.sqrt(u@(a-u@a)**2))
    alpha = min(1.,off/cost,LIMIT/max(sd,1.e-15)) if min(off,cost)>0 else 0.
    return dict(dim=len(norm),low=low,ridge=ridge,cross=[off,np.sqrt(var)],
                score=score,quadratic=2*alpha*off-cost*alpha**2,price=cost*alpha**2,
                alpha=alpha,sd=alpha*sd,offset=np.mean(offsets)*alpha,w=alpha*d)


def fit(p,seen):
    tick = time.monotonic()
    s = state(p,0)
    v = Values(s.parent.basis)
    assert s.K==K and len(v.b.names)==882
    m = [metric(p,t,v,seen) for t in (0,1)]
    G = np.mean([a[0] for a in m],axis=0)
    eq(G,G.T)
    diag = np.mean([a[1] for a in m],axis=0)
    assert diag.min()>0
    F,src = {},[a[-1] for a in m]
    for j,group in enumerate(('S1','S2')):
        for t in (0,1):
            F[j,t],meta = forces(group,p,t,v,m[t][2].mean(0),seen)
            src.append(meta)
            print(p,group,t,round(time.monotonic()-tick,2),flush=True)
    sol = {}
    for k in ('pair','tri','all'):
        keep = np.array([k=='all' or name.startswith(k+'_') for name in v.b.names])
        a = solve(F,G,diag,m,keep)
        print(p,k,a['dim'],a['cross'],a['price'],a['alpha'],a['sd'],a['quadratic'],flush=True)
        if k!='all':
            del a['w']
        sol[k] = a
    compact(OUT/('response'+p+'.json'),dict(phase=p,K=K,models=s.models,cap=CAP,
            metricPerChain=N_METRIC,fit=sol,inputs=src,ridge=RIDGE,limit=LIMIT,
            seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=='__main__':
    seen = set()
    for p in 'GC':
        fit(p,seen)
