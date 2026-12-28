# SPDX-License-Identifier: Apache-2.0
"""Path-overlap moments and a conditional vs raw anchor check, on fixed Full draws."""
from pathlib import Path
import argparse
import json
import resource
import time
import numpy as np

from bridge import shifts, log_gaussian
from crystalguide import weights
from full import K,C,N,COLUMNS,state,settings,name,check
from stats31 import ratio_rows, summarize, combine
from train import compact, sha, WORK, OUTPUT
from umbrella import q
from uncertainty import _motion

M=3


def read(path):
    return json.loads(path.read_bytes())


def rows(f,c,x,d,seeds):
    # Keep the angular trace common. Independently evaluate the complete
    # Full states on representative translated draws from every chain.
    p=f.parent
    xt=x.reshape(-1,N,2)
    n=len(xt)
    got=np.empty((n,3,M))
    pin=np.empty((n,2))
    worst=0.
    proposals=[shifts(p,n,s) for s in seeds]
    for j in range(0,n,256):
        sl=slice(j,j+256)
        b=xt[sl]
        u=p.ev(b,2)
        delta=f.corrections(b)[0]
        v=u.copy()
        v[:,0]+=delta[:,0]
        v[:,2]+=delta[:,1]
        v[:,5:]+=delta[:,2:]
        price=K*(delta[:,2:]**2).sum(1)
        wpin=1/(1+q(u)/C) if c['guide'] else np.ones(len(u))
        T=f.kinetic(v)
        pin[sl]=np.c_[T+u[:,4],T]
        for k,val in [('logFull',delta[:,0]),('priceFull',price),('qParent',q(u)/N),
                      ('qFull',q(v)/N),('pinW',wpin),('pinB',T-K*q(v))]:
            worst=max(worst,check(val,d[k].ravel()[sl],1.e-6))
        for rep,(a0,h0) in enumerate(proposals):
            a,h=a0[sl],h0[sl]
            mid=b-a[:,None,None]*h[:,None,:]/2
            pos=[mid,mid-h[:,None,:]/2,mid+h[:,None,:]/2]
            anchors=[p.ev(y,int(k>0)) for k,y in enumerate(pos)]
            w,raw,_=weights([s[:,0] for s in anchors],[s[:,1] for s in anchors],
                            [q(s)/C if c['guide'] else np.zeros(len(u)) for s in anchors],
                            log_gaussian(p,h))
            left,right=anchors[1:]
            for z in (left,right):
                z[:,2]+=delta[:,1]
                z[:,5:]+=delta[:,2:]
            energy=(p.kinetic(left)+p.kinetic(right))/2+u[:,4]
            if j%x.shape[1]==0:
                l,r=[f.ev(y[:8],1) for y in pos[1:]]
                direct=(p.kinetic(l)+p.kinetic(r))/2+u[:8,4]
                worst=max(worst,check(direct,energy[:8],1.e-6))
            got[sl,:,rep]=np.c_[energy,w,raw*wpin]
    y=got.reshape((*x.shape[:2],3,M))
    worst=max(worst,check(y[:,:,0,0],d['E'],1.e-6),check(y[:,:,1,0],d['W'],1.e-6))
    return pin.reshape((*x.shape[:2],2)),y,worst


def run(phase,t,i,smoke):
    start=time.monotonic()
    key=name(phase,t,i)
    f,_,h=state(phase,t)
    card=OUTPUT/(key+'.json')
    target=OUTPUT/('over'+key+'.json')
    code=sha(Path(__file__))
    if not smoke and target.exists():
        old=read(target)
        assert old['source']==sha(card) and old['implementation']==code
        return
    base=read(card)
    cfg=base['cfg']
    assert cfg==settings(phase,t,i,h,False) and base['columns']==COLUMNS
    with np.load(WORK/(key+'.npz'),allow_pickle=False) as bank:
        assert json.loads(bank['meta'].item())==cfg
        x,y=bank['x'],bank['rows']
    assert _motion(x,key)==base['motion']
    if smoke:
        # Preserve the complete first shift stream for anchor comparisons
        # by shortening at the input to this script only on the fluid.
        assert phase=='G'
        x,y=x[:,:128],y[:,:128]
    d=dict(zip(COLUMNS,y.transpose(2,0,1)))
    F=1+d['qParent']/3
    wp=1/F if cfg['guide'] else np.ones_like(F)
    check(wp,d['pinW'])
    common=wp*F/(1+F)
    seeds=[]
    worst=0.
    orig=ratio_rows(d['E'],d['W'])
    if phase=='C':
        seeds=[cfg['shift']+v*10000 for v in range(M)]
        pinned,Y,worst=rows(f,cfg,x,d,seeds)
        ep,tp=pinned.transpose(2,0,1)
        def est(k):
            w=Y[:,:,k]
            return np.stack([(Y[:,:,0]*w).mean(2),w.mean(2)],axis=2)
        shifts3,anchor=est(1),est(2)
    else:
        ep,tp=d['E'],d['T']
        shifts3=anchor=orig
    item=dict(E=orig,E3=shifts3,Eanchor=anchor,pin=ratio_rows(ep,wp),
              common=ratio_rows(ep,common),commonT=ratio_rows(tp,common),
              commonV=ratio_rows(ep-tp,common),hard=ratio_rows(d['qParent']>30,common))
    for k in ['logFull','priceFull','Bragg']:
        item[k]=ratio_rows(d[k],common)
    forms={k:{k:1} for k in item}
    forms.update(delta={'E3':1,'E':-1},anchorCheck={'Eanchor':1,'E3':-1},
                 projection={'E3':1,'pin':-1})
    r=summarize(item,forms)
    var=np.average((ep-np.average(ep,weights=wp))**2,weights=wp)
    if not smoke:
        np.testing.assert_allclose(r['stats']['E']['value'],base['stats']['E']['value'],atol=2.e-8,rtol=0.)
        compact(target,dict(key=key,source=sha(card),implementation=code,
                  seed=cfg['seed'],shifts=seeds,anchorError=worst,pinVariance=var,
                  seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss,**r))
    print(key,seeds,time.monotonic()-start,r['stats']['delta']['value'],r['stats']['anchorCheck']['value'],flush=True)

def pool():
    jobs={}
    streams=set()
    for i in range(4):
        for p in 'GC':
            for t in (0,1):
                k=name(p,t,i)
                r=read(OUTPUT/('over'+k+'.json'))
                assert r['implementation']==sha(Path(__file__)) and r['source']==sha(OUTPUT/(k+'.json'))
                seeds=[r['seed']]+r['shifts']
                assert streams.isdisjoint(seeds)
                streams.update(seeds)
                jobs[p,t,i]=r
    def reduce(ii,tt,z):
        phases={'G':{'G':1},'C':{'C':1},'gap':{'G':1,'C':-1}}[z]
        parts=[(coef/len(tt)/len(ii)*(1 if i%2==0 else -1)*2,jobs[p,t,i]['stats'])
                        for p,coef in phases.items() for t in tt for i in ii]
        return {k:combine([(c,r[k]) for c,r in parts]) for k in parts[0][1]}
    groups={}
    for tag,ii in [('01',[0,1]),('23',[2,3]),('all',range(4))]:
        out=groups[tag]={}
        for a,tt in [('both',[0,1]),('10',[0]),('11',[1])]:
            out[a]={p:reduce(ii,tt,p) for p in ('G','C','gap')}
        g=out['both']['gap']
        print(tag,*[(k,g[k]['value']) for k in ('E','E3','pin','common','delta','anchorCheck')])
    compact(OUTPUT/'overlap.json',dict(directMinusGuide=groups,seconds=sum(j['seconds'] for j in jobs.values()),
            peakKiB=max(j['peakKiB'] for j in jobs.values())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['run','pool','smoke'])
    args=cli.parse_args()
    if args.mode=='smoke':
        run('G',0,1,True)
    elif args.mode=='run':
        for i in range(4):
            for p in 'GC':
                for t in (0,1):
                    run(p,t,i,False)
    else:
        pool()
