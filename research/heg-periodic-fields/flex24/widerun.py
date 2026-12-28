# SPDX-License-Identifier: Apache-2.0
"""Fresh 128-electron verification with three transition kernels. See wide-verify.md."""
import argparse
import json
from pathlib import Path
import resource
import time
import numpy as np

import full
import mala
from actual import kinetic
from carry import read
from stats31 import ratio_rows, summarize, combine
from train import compact, load, OUTPUT, WORK, register, sha
from uncertainty import _motion
from wide import models

N=128
METHODS=('direct','guide','mala')
COLS=['logParent' if k=='logSmall' else 'parent' if k=='small' else
      'priceParent' if k=='priceSmall' else k for k in full.COLUMNS]


class Wave(full.Full):
    def __init__(self,old,pack):
        self.parent=old.parent
        self.kernel=pack[0]
        # Index zero is Wide, one is Full in the larger basis.
        self.w=pack[1][[-1,0]].copy()
        self.b=pack[2][[-1,0]]
        self.offset=self.b[0]
        assert self.parent.n==N and self.parent.rs==31

    def corrections(self,x,order=2):
        a=self.kernel(x,order,self.w)
        a[:,:,0]-=self.b
        return [full.transform(a[:,k],1.,full.LIM) for k in (0,1)]


class Drift:
    """Target log amplitude with a position-only proposal drift."""
    def __init__(self,f):
        self.f=f
        self.grid=f.grid if hasattr(f,'grid') else f.site

    def ev(self,x):
        z=self.f.parent.ev(x)
        z[:,0]+=self.f.logratio(x)
        assert np.isfinite(z).all()
        return z


def config(p,t,i,pack,smoke):
    seed=(65900000 if smoke else 65000000)+i*100+(p=='C')*10+t
    return dict(phase=p,n=N,rs=31,tw=t,rep=i,seed=seed,
                shift=seed+10000 if p=='C' else None,
                chains=12,burn=128 if smoke else 4096,count=128 if smoke else 4096,
                step=(.082 if p=='G' else .093) if i%3!=2 else [.112,.143],
                leaps=7,gauss=.048,guide=i%3==1,method=METHODS[i%3],
                fit=pack[-1],code={f:sha(Path(f)) for f in (
                'flex24/widerun.py','flex24/full.py','flex24/wide.cpp','flex24/angular.cpp',
                'grid/mala.py','grid/umbrella.py','motion/crystalguide.py','motion/bridge.py')})


def sample(f,c):
    if c['method']!='mala':
        return full.sample(f,c)
    args=[c[k] for k in ('seed','chains','burn','count','step','leaps')]
    x,acc,_=mala.draw(Drift(f),*args,0.,ramp=True)
    assert x.shape==(c['chains'],c['count'],N,2) and np.min(acc)>0.
    check=Drift(f).ev(x[:,-1])
    full.check(check[:,0],f.ev(x[:,-1],1)[:,0])
    return x,dict(accept=acc,ramp=True,thin=7)


def summarize_wide(rows,c,seconds):
    d=dict(zip(COLS,rows.transpose(2,0,1)))
    w=d['W']
    u,v=d['logFull'],d['logParent']
    assert max(abs(u).max(),abs(v).max())<=full.LIM
    pin=d['pinW']
    obj={k:ratio_rows(d[k],w) for k in ('E','T','B','priceForm','priceFull','logFull','Bragg')}
    obj.update(flex=ratio_rows(d['flex'],w*np.exp(-2*u)),
               parent=ratio_rows(d['parent'],w*np.exp(2*(v-u))),
               pinB=ratio_rows(d['pinB'],pin),hard=ratio_rows(d['qFull']>30,pin),
               parentTail=ratio_rows(d['qParent']>30,pin))
    forms={k:{k:1} for k in obj}
    forms.update(gain={'parent':1,'E':-1},gainPrice={'parent':1,'priceForm':-1},
                 vsFlex={'flex':1,'E':-1},vsFlexPrice={'flex':1,'priceForm':-1},
                 check={'E':1,'priceForm':-1})
    r=summarize(obj,forms)
    if c['method']=='mala':
        order=np.arange(len(rows)).reshape(-1,2,2).transpose(0,2,1).ravel()
        alt=summarize({k:y[order] for k,y in obj.items()},forms)
        for k,vv in r['stats'].items():
            vv['steps']=alt['stats'][k]['start']
    flags=[]
    for k,z in r['stats'].items():
        z['maxBlockSE']=max(z['blocks'].values())
        z['ESSperSecond']=w.size/(z['tau']*seconds) if z['tau']>0 else None
        if k in ('E','gain','gainPrice','B','Bragg','check','pinB','vsFlex'):
            for field in ('value','time','start','steps'):
                if field not in z or (field=='value' and k not in ('B','check','pinB')):
                    continue
                if abs(z[field][0])>max(1.e-8,3*z[field][1]):
                    flags.append((k,field,z[field]))
            if z['lagLimit']:
                flags.append((k,'lagLimit'))
    for k in ('E','flex','parent'):
        z=r['weights'][k]
        if z['ESS']<.25 or z['maxRelative']>100 or z['sign']<.2:
            flags.append((k,'weight',z))
    r.update(flags=flags,proposalEnergyVariance=d['E'].var(),rangeLog=[u.min(),u.max()],
             maxQ=d['qFull'].max(),rawTailVisits=int(np.sum(d['qFull']>30)),
             maxPrice=d['priceFull'].max())
    return r


def name(p,t,i):
    return f'wide{p}{i}1{t}'


def run(p,t,i,smoke):
    old=full.state(p,t)[0]
    pack=models(p)
    f=Wave(old,pack)
    cfg=config(p,t,i,pack,smoke)
    key=name(p,t,i)
    target=OUTPUT/(key+'.json')
    bank=WORK/(key+'.npz')
    if not smoke and target.exists():
        meta=read(target)
        assert meta['cfg']==cfg and bank.is_file()
        return
    start=time.monotonic()
    x,proposals=sample(f,cfg)
    sec=time.monotonic()-start
    print(key,'sample',sec,np.mean(proposals['accept'],axis=-1),flush=True)
    motion=_motion(x,key)
    y,checks=full.measure(f,old,x,cfg)
    elapsed=time.monotonic()-start
    r=summarize_wide(y,cfg,elapsed)
    d=dict(cfg=cfg,columns=COLS,checks=checks,proposals=proposals,motion=motion,
           seconds=time.monotonic()-start,sampleSeconds=sec,peakKiB=resource.getrusage(0).ru_maxrss,**r)
    if not smoke:
        tmp=bank.with_suffix('.partial')
        with tmp.open('wb') as g:
            np.savez(g,x=x,rows=y,meta=json.dumps(cfg))
        tmp.replace(bank)
        compact(target,d)
    print(key,'smoke' if smoke else 'result',elapsed,*[r['stats'][k]['value'] for k in ('E','gain','check')],flush=True)

def pool(ii):
    cards={}
    seen=set()
    for p in 'GC':
        pack=models(p)
        for j in pack[3]['jobs']:
            register(j,seen)
        for i in range(5,9):
            for t in (0,1):
                register(read(OUTPUT/f'wmx{p}128r31A{i}1{t}.json')['source'],seen)
        for i in range(4):
            for t in (0,1):
                original=read(OUTPUT/(full.name(p,t,i)+'.json'))
                register(dict(ids=original['motion']['chainIDs'],streams=[original['cfg']['seed']]+
                    ([original['cfg']['shift']] if p=='C' else [])),seen)
        for i in ii:
            for t in (0,1):
                k=name(p,t,i)
                d=read(OUTPUT/(k+'.json'))
                c=d['cfg']
                assert c==config(p,t,i,pack,False) and d['columns']==COLS
                paths=d['motion']['chainIDs']
                register(dict(ids=paths,streams=[c['seed']]+([c['shift']] if p=='C' else [])),seen)
                assert len(paths)==12 and d['motion']['minFrequency']>0
                cards[p,i,t]=d
    def arm(p,jj,tt):
        group=[cards[p,i,t] for i in jj for t in tt]
        return {k:combine([(1/len(group),d['stats'][k]) for d in group]) for k in group[0]['stats']}
    out={}
    groups=dict(all=ii)
    groups.update({m:[i for i in ii if METHODS[i%3]==m] for m in METHODS})
    groups.update({str(i):[i] for i in ii})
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
    result=dict(pooled=out,seconds=sum(j['seconds'] for j in cards.values()),
                peakKiB=max(j['peakKiB'] for j in cards.values()),
                flags={name(p,t,i):d['flags'] for (p,i,t),d in cards.items() if d['flags']})
    compact(OUTPUT/('widePool'+''.join(map(str,ii))+'.json'),result)


def controls():
    report={}
    for p in 'GC':
        for t in (0,1):
            f=Wave(full.state(p,t)[0],models(p))
            x=load(p,0,t)[0][0,-1:].copy()
            z=f.ev(x,2)
            for j in range(3):
                y=x.copy()
                perm=np.arange(N)
                if j==0:
                    perm[[0,-1]]=[N-1,0]
                    y=y[:,perm]
                    sign=-1
                else:
                    y[:,0]+=f.L[j-1]
                    sign=-1 if j==1 or t else 1
                u=f.ev(y,2)
                assert u[0,1]==sign*z[0,1]
                full.check(u[:,[0,2,4]],z[:,[0,2,4]])
                full.check(u[:,5:].reshape(N,2),z[:,5:].reshape(N,2)[perm])
            steps=[kinetic(f,x,h) for h in (.001,.0005)]
            assert max(k['absoluteError'] for k in steps)<.015
            report[p+str(10+t)]=steps
            print(p,t,steps,flush=True)
    compact(OUTPUT/'wideActual.json',report)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['controls','smoke','run','pool'])
    cli.add_argument('reps',type=int,nargs='*')
    args=cli.parse_args()
    assert len(set(args.reps))==len(args.reps) and set(args.reps)<=set(range(6))
    if args.mode=='controls':
        controls()
    elif args.mode=='pool':
        assert args.reps
        pool(args.reps)
    else:
        assert args.reps
        for i in args.reps:
            for p in 'GC':
                for tw in range(1 if args.mode=='smoke' else 2):
                    run(p,tw,i,args.mode=='smoke')
