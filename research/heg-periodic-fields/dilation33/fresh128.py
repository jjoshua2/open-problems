# SPDX-License-Identifier: Apache-2.0
"""New independent trials of the frozen two-size average on the 128/33 G fluid."""
import argparse
import json
from pathlib import Path
import time
import resource
from math import fsum,sqrt,hypot
import numpy as np
from trial33 import Trial,OUT,WORK,RESCAP
from sample import config,init,paths,measure,anchors,stat,checks,_motion,read,sha,compact,eq
from share33 import parameters,evaluate
from full import transform
from tails import derivative
from stats31 import combine
from ledger33 import difference

BITS=(0,1)
TESTS=('E','T','V','B','gain','gainPrice','weak0','weak1','reverse','baseline','Bragg')
CODE=['dilation33/fresh128.py','dilation33/share33.py','dilation33/tails.py','dilation33/ledger33.py']
def key(t,smoke=False):
    return 'fresh128G1'+str(t)+('test' if smoke else '')

class Shared(Trial):
    def __init__(self,t):
        super().__init__(128,'G',t,'local')
        self.params,hashes,self.train=parameters(self)
        self.models.append(hashes['64'])
        self.prior=Trial(128,'G',t,'local')
        # Trial.logratio, Trial.layers and the finite difference checker use
        # only the three active layers of the candidate.
        mean=self.params.mean(0)
        self.W[-1]=mean[:-1]
        self.center[-1]=mean[-1]
        self.full=np.vstack((self.W,self.prior.W[-1]))
        self.c=np.r_[self.center,self.prior.center[-1]]

    def fields(self,x,order):
        # measure() needs the local-fit state plus the increment to Shared.
        z=self.basis(x,order,self.full)
        z[:,:,0]-=self.c
        a,b,h,l=[transform(z[:,j],1.,r) for j,r in enumerate((*self.caps,RESCAP))]
        return a+b+l,h-l

def point(s,x,y):
    a=s.prior.ev(x,2)
    b=s.ev(x,2)
    v=evaluate(s,x,s.params)
    eq(v[:,3],s.layers(x,1)[-1])
    eq(v[:,1],s.prior.layers(x,1)[-1])
    eq(s.kinetic(a)+a[:,4],y[:,4])
    eq(s.kinetic(b)+b[:,4],y[:,1])
    eq(b[:,0]-a[:,0],y[:,5])
    eq(s.K*((b[:,5:]-a[:,5:])**2).sum(1),y[:,6])
    return float(abs(s.kinetic(a)+a[:,4]-y[:,4]).max())

def details(s,X,y,d):
    loc=sorted({tuple(v['index']) for v in d['influence'].values() if v['squareShare']>.1})
    out=[]
    for i,j in loc:
        x=X[i,j][None]
        row=y[i,j]
        pair=[derivative(u,x) for u in (s.prior,s)]
        error=[]
        for k in range(3):
            (ga,ta),(gb,tb)=[q[1][k] for q in pair]
            price=s.K*((gb[:,-1]-ga[:,-1])**2).sum()
            ep=row[1]-row[2]
            error.append([ta[-1]+ep-row[4],tb[-1]-row[2],tb[-1]-s.K*(gb[:,-1]**2).sum()-row[3],price-row[6]])
        passed=bool(abs(np.array(error[1])).max()<.03)
        out.append(dict(index=[i,j],row=row,derivatives=[q[0] for q in pair],error=error,passed=passed))
    return out

def run(t,smoke):
    tick=time.monotonic()
    s=Shared(t)
    cfg=config(s,0,smoke)
    cfg.update(arm='shared',seed=94200100+t+1000000*smoke,chains=8)
    cfg['source'].update({p:sha(Path(p)) for p in CODE})
    assert cfg['seed'] not in s.train and cfg['guide']
    name=key(t,smoke)
    file=OUT/(name+'.json')
    bank=WORK/(name+'.npz')
    if file.exists():
        d=read(file)
        assert cfg==d['cfg'] and (smoke or sha(bank)==d['bank'])
        return
    assert not bank.exists()
    init(s,cfg)
    print(name,'start',cfg['seed'],flush=True)
    X,info=paths(s,cfg)
    elapsed=time.monotonic()-tick
    print(name,'sampled',X.shape,elapsed,flush=True)
    y,prior=measure(s,cfg,X)
    energy=time.monotonic()-tick-elapsed
    _,anchor=anchors(s,X,y,cfg)
    audit=point(s,X[:,-1],y[:,-1])
    test=checks(s,X[1:2,-1]) if smoke else None
    motion=_motion(X,name)
    d=stat(y,time.monotonic()-tick)
    for k,h in prior['stats'].items():
        eq(d['stats'][{'check':'weak0','Wide':'baseline'}.get(k,k)]['value'],h['value'])
    tails=details(s,X,y,d) if not smoke else []
    if not smoke:
        tmp=bank.with_suffix('.partial')
        with tmp.open('xb') as f:
            np.savez(f,x=X,rows=y,meta=json.dumps(cfg))
        tmp.replace(bank)
    card=dict(**d,key=name,cfg=cfg,bank=None if smoke else sha(bank),info=info,motion=motion,
              sampleSeconds=elapsed,evalSeconds=energy,point=prior['maxPointError'],audit=audit,
              tests=test,tails=tails,anchor=anchor,seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(file,card)
    print(name,'complete',round(card['seconds'],1),*[d['stats'][k]['value'] for k in ('E','B','gainPrice')],d['flags'],flush=True)

def deletion(d,k):
    # Recompute ratios for all deletions. No block width depends on the chain count.
    def calc(skip):
        def f(h):
            l=d['names'].index(h)
            a,b=[fsum(t[l][j] for i,t in enumerate(d['sums']) if i!=skip) for j in (0,1)]
            assert b>0
            return a/b
        return fsum(c*f(h) for h,c in d['forms'][k].items())
    full=calc(None)
    delta=np.array([calc(i)-full for i in range(8)])
    eq([full,sqrt(7)*delta.std()],d['stats'][k]['value'])
    return delta

def summary():
    seen=set()
    for path in list(OUT.glob('local*1?r?.json'))+list(OUT.glob('carry*1?r?.json')):
        a=read(path)
        seen.update(a['motion']['chainIDs']+[a['cfg']['seed'],a['cfg']['shift']])
    cards=[]
    for smoke in (True,False):
        for t in BITS:
            d=read(OUT/(key(t,smoke)+'.json'))
            c=d['cfg']
            assert c['seed']==94200100+t+1000000*smoke and c['guide'] and c['chains']==8
            assert c['count']==(32 if smoke else 4096) and c['burn']==(128 if smoke else 4096)
            assert all(sha(Path(p))==v for p,v in c['source'].items())
            assert d['motion']['minFrequency']>0
            ids=d['motion']['chainIDs']+[c['seed']]
            assert len(set(ids))==9 and seen.isdisjoint(ids)
            seen.update(ids)
            if not smoke:
                assert len(d['bank'])==64
                cards.append(d)
    obj={}
    for label,f in [('mean',(.5,.5)),('contrast',(-1.,1.))]:
        obj[label]={}
        for k in TESTS:
            a=combine([(u,d['stats'][k]) for u,d in zip(f,cards)])
            delta=np.concatenate([u*deletion(d,k) for u,d in zip(f,cards)])
            v=a['value'][0]
            a['delete']=dict(range=[v+delta.min(),v+delta.max()],reversals=int(np.count_nonzero((v+delta)*v<0)))
            obj[label][k]=a
    orig=read(OUT/'study.json')['128']['local']['panels']
    obj['rawSaving']=difference(orig['all']['G']['E']['value'],obj['mean']['E']['value'])
    old=difference(*[orig[str(t)]['G']['E']['value'] for t in (11,10)])
    obj['contrastChange']=difference(obj['contrast']['E']['value'],old)
    f=OUT/'fresh.json'
    for k in ('mean','contrast'):
        print(k,[(h,obj[k][h]['value']) for h in ('E','gain','gainPrice','B')])
    if f.exists():
        assert read(f)==json.loads(json.dumps(obj))
    else:
        compact(f,obj)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=('smoke','sample','reduce'))
    a=ap.parse_args()
    if a.stage=='reduce':
        summary()
    else:
        for t in BITS:
            run(t,a.stage=='smoke')
