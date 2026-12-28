# SPDX-License-Identifier: Apache-2.0
"""Independent local energy and sampler test on 128/32 Refit plus Wide."""
import argparse
from pathlib import Path
import json
import time
import resource

import numpy as np

from bridge import shifts, log_gaussian, evaluate
from carry import read
from crystalguide import Crystal, weights
from full import check, C, N
from gas import Gas
from order import geometry
from stats31 import combine
from train import OUTPUT, WORK, register, compact, sha
from umbrella import q
from uncertainty import _motion
from wide import models
from widerun import Wave, METHODS, COLS, sample, summarize_wide

RS=32
PARENTS={"G":"140f2affb3d74ff8619c4097c776fd747168e7c8c44e275fd6956351d15fa759","C":"a0ebcad8700e8e2568609bd4a848a300dcbb6cb3bb629077e1620824f391c553"}
COLUMNS=[k.replace('flex','refit') for k in COLS]


class Transfer(Wave):
    def __init__(self,parent,pack):
        self.parent=parent
        self.kernel=pack[0]
        self.w=pack[1][[-1,0]].copy()
        self.b=pack[2][[-1,0]]
        self.offset=self.b[0]
        assert self.n==N and self.rs==RS and abs(self.K-5.e5/(N*RS**2))<1.e-12
        assert not self.domain and self.elastic is None
        np.testing.assert_allclose(self.kernel.cell,parent.L)


def state(p,t):
    model=f'mx{p}128r32Refit'
    assert sha(Path('day/data',model+'.json'))==PARENTS[p]
    s=(Gas if p=='G' else Crystal)(N,t,'gasP' if p=='G' else 'polar',model,rs=RS)
    pack=models(p)
    assert pack[3]['spin']==s.spin and s.tw==t
    return Transfer(s,pack),pack[-1]


def config(p,t,i,smoke):
    seed=(66900000 if smoke else 66000000)+100*i+10*(p=='C')+t
    return dict(phase=p,n=N,rs=RS,tw=t,rep=i,seed=seed,shift=seed+10000 if p=='C' else None,
            chains=12,burn=128 if smoke else 4096,count=128 if smoke else 4096,
            step=(.082 if p=='G' else .093) if i%3!=2 else [.112,.143],leaps=7,
            gauss=.048,guide=i%3==1,method=METHODS[i%3],
            original=PARENTS[p],fit=models(p)[-1],
            code={f:sha(Path(f)) for f in (
                'flex24/at32.py','flex24/widerun.py','flex24/full.py','flex24/wide.cpp','flex24/angular.cpp',
                'grid/mala.py','grid/umbrella.py','motion/crystalguide.py','motion/bridge.py')})


def stencil(f,x):
    y=f.ev(x,2)
    results=[]
    for h in (.001,.0005):
        delta=h*np.eye(N*2).reshape(-1,N,2)
        b=x+np.concatenate([k*delta for k in (-2,-1,1,2)])
        v=np.vstack([f.parent.ev(z) for z in np.array_split(b,8)])
        w=v[:,0]+f.logratio(b)-y[0,0]
        l,m,p,s=(y[0,1]*v[:,1]*np.exp(w)).reshape(4,-1)
        g=(l-8*m+8*p-s)/(12*h)
        ke=-f.K*(-l+16*m-30+16*p-s).sum()/(12*h*h)
        err=abs(ke-f.kinetic(y)[0])
        assert err<.02,(h,err)
        results.append(dict(h=h,kineticError=err,gradient=check(g,y[0,5:],3.e-6)))
    return results


def measure(f,X,cfg):
    """Build both endpoint log derivatives before applying the kinetic operator."""
    p=f.parent
    crystal=cfg['phase']=='C'
    guide=cfg['guide']
    points=X.reshape(-1,N,2)
    if crystal:
        a,h=shifts(p,len(points),cfg['shift'])
    star=geometry(N)[1]['Bragg']
    out=np.empty((len(points),len(COLUMNS)))
    worst={}
    def verify(name,a,b):
        worst[name]=max(worst.get(name,0.),check(a,b,1.e-6))
    for i in range(0,len(points),256):
        sl=slice(i,i+256)
        x=points[sl]
        base=p.ev(x,2)
        j,first=f.corrections(x)
        def dress(z):
            u=z.copy()
            u[:,0]+=j[:,0]
            u[:,2]+=j[:,1]
            u[:,5:]+=j[:,2:]
            return u
        pinned=dress(base)
        qx=q(base)
        pinw=1/(1+qx/C) if guide else np.ones(len(x))
        w=pinw
        raw=np.ones(len(x))
        if crystal:
            half=h[sl,None,:]/2
            m=x-a[sl,None,None]*half
            L,R=m-half,m+half
            # The Full and Wide factors are translationally invariant. Restore
            # each gradient only after evaluating the guide of the native parent.
            mid,l,r=p.ev(m),p.ev(L,1),p.ev(R,1)
            qs=[q(z)/C if guide else np.zeros_like(qx) for z in (mid,l,r)]
            w,raw,_=weights([z[:,0] for z in (mid,l,r)],[z[:,1] for z in (mid,l,r)],
                            qs,log_gaussian(p,h[sl]))
        else:
            l=r=base
        assert np.max(abs(w))<=1/.35+1.e-8 and np.all(abs(l[:,1]*r[:,1])==1)
        left,right=dress(l),dress(r)
        t=(f.kinetic(left)+f.kinetic(right))/2
        B=t-f.K*np.einsum('ij,ij->i',left[:,5:],right[:,5:])
        pinB=f.kinetic(pinned)-f.K*q(pinned)
        E0=(p.kinetic(l)+p.kinetic(r))/2+base[:,4]
        pw=f.K*np.sum(j[:,2:]**2,axis=1)
        pf=f.K*np.sum(first[:,2:]**2,axis=1)
        bragg=(abs(np.exp(1j*(x@star.T)).mean(1))**2).mean(1)
        out[sl]=np.c_[w,t+base[:,4],t,B,E0,E0+pf,E0+pw,j[:,0],first[:,0],pf,pw,pinw,pinB,bragg,
                      qx/N,q(pinned)/N]
        if i%X.shape[1]==0:
            col=slice(0,6)
            y=x[col]
            args=(a[sl][col],h[sl][col]) if crystal else ()
            ref=evaluate(f,y,base[col,4],*args)
            verify('W',raw[col],ref[:,1])
            verify('E',t[col]+base[col,4],ref[:,2])
            verify('B',B[col],ref[:,4])
            verify('log',j[col,0],f.logratio(y))
            verify('K',t[col],(p.kinetic(l[col])+p.kinetic(r[col]))/2
                   -f.K*(j[col,1]+((l[col,5:]+r[col,5:])*j[col,2:]).sum(1))-pw[col])
            if crystal and guide:
                anchors=[f.ev(v[col],1) for v in (m,L,R)]
                sq=[((z[:,5:]-j[col,2:])**2).sum(1)/C for z in anchors]
                alt=weights([z[:,0] for z in anchors],[z[:,1] for z in anchors],sq,
                            log_gaussian(p,h[sl][col]))[0]
                verify('guide',w[col],alt)
    assert np.isfinite(out).all()
    return out.reshape(*X.shape[:2],-1),worst

def name(p,t,i):
    return f'rs32{p}{i}1{t}'


def rename(obj):
    if isinstance(obj,dict):
        return {rename(k):rename(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):
        return [rename(v) for v in obj]
    if isinstance(obj,str):
        return obj.replace('Flex','Refit').replace('flex','refit')
    return obj


def run(p,t,i,smoke):
    cfg=config(p,t,i,smoke)
    key=name(p,t,i)
    card=OUTPUT/(key+'.json')
    bank=WORK/(key+'.npz')
    if card.exists() and not smoke:
        assert read(card)['cfg']==cfg and bank.is_file()
        return
    f,fit=state(p,t)
    assert cfg['fit']==fit
    start=time.monotonic()
    X,info=sample(f,cfg)
    sec=time.monotonic()-start
    print(key,'sample',sec,np.mean(info['accept'],axis=-1),flush=True)
    tests=stencil(f,X[0,-1:]) if smoke else None
    motion=_motion(X,key)
    rows,worst=measure(f,X,cfg)
    stats=rename(summarize_wide(rows,cfg,time.monotonic()-start))
    result=dict(cfg=cfg,columns=COLUMNS,checks=worst,proposals=info,motion=motion,**stats,
            seconds=time.monotonic()-start,sampleSeconds=sec,peakKiB=resource.getrusage(0).ru_maxrss)
    if not smoke:
        tmp=bank.with_suffix('.partial')
        with tmp.open('wb') as g:
            np.savez(g,x=X,rows=rows,meta=json.dumps(cfg))
        tmp.replace(bank)
        compact(card,result)
    print(key,'smoke' if smoke else 'result',result['seconds'],
          *[stats['stats'][k]['value'] for k in ('E','gain','check')],flush=True)
    return dict(phase=p,tw=t,method=cfg['method'],stencil=tests,checks=worst)


def pool(ii):
    jobs={}
    seen=set()
    for p in 'GC':
        for j in models(p)[3]['jobs']:
            register(j,seen)
        for i in (0,1):
            for t in (0,1):
                # Training and the independent reweighting cross-check are disjoint.
                path=Path('motion/data',f'stats_mx{p}128r32R{i}1{t}.json')
                z=read(path)
                assert z['modelSHA256']==PARENTS[p]
                register(dict(ids=z['motion']['chainIDs'],streams=z['streams']),seen)
        for i in ii:
            for t in (0,1):
                k=name(p,t,i)
                d=read(OUTPUT/(k+'.json'))
                c=d['cfg']
                assert c==config(p,t,i,False) and d['columns']==COLUMNS
                paths=d['motion']['chainIDs']
                register(dict(ids=paths,streams=[c['seed']]+([c['shift']] if p=='C' else [])),seen)
                assert len(paths)==12 and d['motion']['minFrequency']>0
                jobs[p,i,t]=d
    def arm(p,jj,tt):
        group=[jobs[p,i,t] for i in jj for t in tt]
        return {k:combine([(1/len(group),d['stats'][k]) for d in group]) for k in group[0]['stats']}
    groups={'all':ii}
    groups.update({m:[i for i in ii if METHODS[i%3]==m] for m in METHODS})
    groups.update({str(i):[i] for i in ii})
    out={}
    for tag,jj in groups.items():
        if not jj:
            continue
        out[tag]={}
        for tw,tt in [('both',[0,1]),('10',[0]),('11',[1])]:
            g,c=arm('G',jj,tt),arm('C',jj,tt)
            gap={j:combine([(1,g[j]),(-1,c[j])]) for j in g}
            out[tag][tw]=dict(G=g,C=c,gap=gap)
            if tw=='both':
                print(tag,*(a['E']['value'] for a in (g,c,gap)),'gain',g['gain']['value'],c['gain']['value'])
    result=dict(pooled=out,seconds=sum(j['seconds'] for j in jobs.values()),
                peakKiB=max(j['peakKiB'] for j in jobs.values()),
                flags={name(p,t,i):d['flags'] for (p,i,t),d in jobs.items() if d['flags']})
    compact(OUTPUT/('rs32Pool'+''.join(map(str,ii))+'.json'),result)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['smoke','run','pool'])
    cli.add_argument('reps',type=int,nargs='+')
    args=cli.parse_args()
    assert len(set(args.reps))==len(args.reps) and set(args.reps)<=set(range(6))
    if args.mode=='pool':
        pool(args.reps)
    else:
        controls=[]
        for i in args.reps:
            for p in 'GC':
                for t in ([i%2] if args.mode=='smoke' else [0,1]):
                    checks=run(p,t,i,args.mode=='smoke')
                    if args.mode=='smoke':
                        controls.append(checks)
        if args.mode=='smoke':
            compact(OUTPUT/'rs32Controls.json',controls)
