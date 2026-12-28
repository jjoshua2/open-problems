# SPDX-License-Identifier: Apache-2.0
"""Validated production paths, signed ratios and common reductions."""
from pathlib import Path
import json
from itertools import product
import numpy as np

from coupled import DIR,TMP
from train import OUTPUT,WORK,sha,compact
from uncertainty import _motion
from stats31 import summarize,combine,ratio_rows

NAMES=('G','C')
BASE=('flex24/innerdirect.py','flex24/innerfit.py','flex24/innergrid.py','flex24/innerscore.py',
      'flex24/wide.py','flex24/wide.cpp','flex24/angular.py','flex24/angular.cpp','flex24/full.py',
      'grid/umbrella.py','motion/crystalguide.py','motion/bridge.py','day/gas.py','day/plane.py',
      'release/run.py','guide31/stats31.py')


def read(path):
    return json.loads(Path(path).read_bytes())


def eq(x,y,tol=2.e-7):
    np.testing.assert_allclose(x,y,rtol=2.e-12,atol=tol,equal_nan=False)


def grid(reps,ns=(64,128)):
    return product(ns,reps,(0,1),NAMES,(0,1))


def key(n,i,g,p,t):
    assert n in (64,128) and p in NAMES and g in (0,1) and t in (0,1) and 0<=i<100
    return 'newInner'+str(70000000+1000*i+100*(n==128)+10*(p=='C')+2*t+g)


def identity(idx):
    n,i,g,p,t=idx
    k=key(*idx)
    card=OUTPUT/(k+'.json')
    d=read(card)
    c=d['cfg']
    assert k=='newInner'+str(c['seed'])
    assert c['code']==sha(Path(BASE[0])) and c['shift']==(c['seed']+200000 if p=='C' else None)
    assert (c['n'],c['rep'],c['guide'],c['phase'],c['tw'])==idx
    assert (c['smoke'],c['rs'],c['chains'],c['burn'],c['count'],c['leaps'],c['step'])==(
        False,32,12,4096,4096,7,.082 if p=='G' else .093)
    assert not d['tests'] and d['motion']['minFrequency']>0 and d['info']['reverse']<1.e-6
    assert d['maxPointError']<1.e-6 and len(set(d['motion']['chainIDs']))==12
    model=f'mx{p}{n}r32Refit.json'
    m=sha(Path('day/data')/model)
    assert m==read(Path('motion/data')/model)['modelSHA256']
    assert c['models']==[m,sha(OUTPUT/f'wide{p}.json'),sha(OUTPUT/f'inner{p}.json')]
    return k,d,sha(card)


def guard(reps):
    assert len(set(reps))==len(reps)
    seen=set()
    def add(ids):
        assert not seen.intersection(ids) and len(ids)==len(set(ids))
        seen.update(ids)
    for p,i,t in product(NAMES,range(6),(0,1)):
        for prefix in ('wide','rs32'):
            old=read(OUTPUT/f'{prefix}{p}{i}1{t}.json')
            add(old['motion']['chainIDs']+[old['cfg']['seed']]+([old['cfg']['shift']] if p=='C' else []))
    for n,p,i,t in product([64,128],NAMES,[0,1],[0,1]):
        src=read(OUTPUT/f'umx{p}{n}r32R{i}1{t}.json')['source']
        add(src['ids']+src['streams'])
    for idx in grid(reps):
        k,d,h=identity(idx)
        add(d['motion']['chainIDs']+[d['cfg']['seed']]+([d['cfg']['shift']] if idx[3]=='C' else []))
    return len(seen)


def path(idx):
    k,d,h=identity(idx)
    with np.load(WORK/(k+'.npz'),allow_pickle=False) as f:
        assert d['cfg']==json.loads(f['meta'].item())
        x,y=f['x'],f['rows']
    assert x.dtype==y.dtype==np.float64
    assert x.shape==(12,4096,idx[0],2) and y.shape==(12,4096,10)
    assert _motion(x,k)==d['motion'] and np.isfinite(y).all()
    w,e,T,B,old,U,P,br,pin,q=y.transpose(2,0,1)
    assert abs(U).max()<=.45 and P.min()>=0 and abs(w).max()<=1/.35+1.e-8
    assert np.all((pin>0)&(pin<=1)) and q.min()>=0
    if not idx[2]:
        eq(pin,1.)
    if idx[3]=='G':
        eq(w,pin)
        eq(B,T-5.e5*q/32**2)
    pairs=[(e,w),(T,w),(B,w),(old,w*np.exp(-2*U)),(old+P,w),(br,w),(q>30,pin)]
    actual=np.stack([ratio_rows(u,m).sum(1) for u,m in pairs],axis=1)
    assert d['names']==['E','T','B','Wide','priceForm','Bragg','tail']
    eq(actual,d['sums'],2.e-6)
    return x,y,d,h


def enrich(obj,forms,sec,check=()):
    d=summarize(obj,forms)
    flags=[]
    for k,z in d['stats'].items():
        z['maxBlockSE']=max(z['blocks'].values())
        z['ESSperSecond']=d['count']*d['chains']/(z['tau']*max(sec,1.e-8))
        for h in ('time','start')+(('value',) if k in check else ()):
            if abs(z[h][0])>max(3*z[h][1],1.e-8):
                flags.append([k,h,z[h]])
        if z['lagLimit']:
            flags.append([k,'lagLimit'])
    for k,z in d['weights'].items():
        if z['ESS']<.25 or z['maxRelative']>100 or z['sign']<.2:
            flags.append([k,'weight',z])
    return dict(**d,flags=flags)


def average(jobs):
    assert jobs
    return {k:combine([(1/len(jobs),d['stats'][k]) for d in jobs]) for k in jobs[0]['stats']}


def panels(jobs):
    # input key i,g,p,t for each size
    out={}
    r=sorted({idx[0] for idx in jobs})
    both=(0,1)
    assert set(jobs)==set(product(r,both,NAMES,both))
    for tag,ii,gg,tt in [('all',r,both,both),('10',r,both,[0]),('11',r,both,[1]),
                         ('direct',r,[0],both),('guide',r,[1],both)]+[
                         (f'rep{i}',[i],both,both) for i in r]+[
                         (f'r{i}g{g}',[i],[g],both) for i in r for g in both]:
        G,C=[average([jobs[i,g,p,t] for i,g,t in product(ii,gg,tt)]) for p in NAMES]
        out[tag]=dict(G=G,C=C,gap={k:combine([(1,G[k]),(-1,C[k])]) for k in G})
    return out


def quality(jobs,what):
    w=[j['weights'][what] for j in jobs.values()]
    z=[j['stats'][what] for j in jobs.values()]
    def span(field):
        v=[d[field] for d in z]
        return [min(v),max(v)]
    return dict(minESS=min(d['ESS'] for d in w),minSign=min(d['sign'] for d in w),
                maxRelative=max(d['maxRelative'] for d in w),maxWeight=max(d['maxAbs'] for d in w),
                tau=span('tau'),variance=span('influenceVariance'),rate=span('ESSperSecond'),
                flags={j['key']:j['flags'] for j in jobs.values() if j['flags']})
