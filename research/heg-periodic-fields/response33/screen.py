# SPDX-License-Identifier: Apache-2.0
"""Held-out signed gradient-price comparisons on fixed Shared banks."""
import resource
import time

import numpy as np

from fit import state, load, K, CAP, OUT
from full import transform
from paths import compact, eq, read, sha
from stats31 import ratio_rows, summarize, pool


def step(p):
    path = OUT/('response'+p+'.json')
    d = read(path)
    assert (d['phase'],d['cap'],d['K'])==(p,CAP,K)
    assert d['models']==state(p,0).models
    fit = d['fit']['all']
    w = np.asarray(fit['w'])
    assert w.shape==(882,) and np.isfinite(w).all()
    return w,fit['offset'],d['inputs'],sha(path)


def change(basis,x,w,c):
    a = basis.ev(x,w)
    a[:,0] -= c
    return transform(a,1.,CAP)


def one(j,p,t,seen):
    start = time.monotonic()
    s = state(p,t)
    w,c,_,digest = step(p)
    X,y,src = load(j,p,t,seen)
    a,E,_,_,_,_,_,B,_,_ = y.transpose(2,0,1)
    u = np.empty_like(a)
    P = np.empty_like(a)
    for i,chain in enumerate(X):
        z = change(s.parent.basis,chain,w,c)
        eq(z[:,2:].reshape(len(z),-1,2).sum(1),0.,1.e-10)
        u[i] = z[:,0]
        P[i] = K*(z[:,2:]**2).sum(1)
    b = a*np.exp(2*u)
    rows = dict(Shared=ratio_rows(E,a),new=ratio_rows(E+P,b),price=ratio_rows(P,b),
                oldBragg=ratio_rows(B,a),Bragg=ratio_rows(B,b))
    forms = {k:{k:1} for k in rows}
    forms.update(gain=dict(Shared=1,new=-1),orderChange=dict(Bragg=1,oldBragg=-1))
    r = summarize(rows,forms)
    eq(r['stats']['Shared']['value'],src['energy'])
    A,D = [r['weights'][k] for k in ('Shared','new')]
    r.update(src=src,model=digest,stepQuantiles=np.quantile(u,[0,.01,.5,.99,1]),
             essRatio=D['ESS']/A['ESS'],overlap=bool(D['ESS']>.5*A['ESS'] and D['maxRelative']<100),
             seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    print(j,p,t,r['stats']['gain']['value'],r['essRatio'],round(r['seconds'],2),flush=True)
    return r


if __name__=='__main__':
    seen = set()
    for p in 'GC':
        for meta in step(p)[2]:
            assert seen.isdisjoint(meta['ids'])
            seen.update(meta['ids'])
    records = {}
    for j in ('S3','L1','L2'):
        for p in 'GC':
            for t in (0,1):
                records[j,p,t] = one(j,p,t,seen)
    out = dict(records={f'{j}{p}1{t}':a for (j,p,t),a in records.items()})
    for k,tag in [('S','third'),('L','long')]:
        out[tag] = pool({i:r for i,r in records.items() if i[0][0]==k},list(records['S3','G',0]['forms']))
    out['pass'] = {}
    for p in 'GC':
        q = out['long']['all']['gain'][p]
        out['pass'][p] = bool(q['value'][0]>max(.02,3*q['value'][1],3*q['maxBlockSE'])
                and out['third']['all']['gain'][p]['value'][0]>0
                and all(a['overlap'] for i,a in records.items() if i[1]==p))
        print(p,q,out['pass'][p])
    compact(OUT/'screen.json',out)
