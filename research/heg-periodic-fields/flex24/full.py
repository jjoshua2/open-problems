# SPDX-License-Identifier: Apache-2.0
"""Independent trajectories of the unshrunk local angular fit. See step.md."""
import argparse
import json
from pathlib import Path
import resource
import time

import numpy as np

from angular import CAP, Dressed
from bridge import shifts, log_gaussian, evaluate
from crystalguide import Crystal, weights
from gas import Gas
from order import geometry
from score import candidate
from stats31 import combine, ratio_rows, summarize
from train import compact, OUTPUT, WORK, register, sha
from umbrella import q, leap
from uncertainty import _motion

N=128
LIM=2*CAP
C=3*N
K=5.e5/(31**2*N)
COLUMNS='W E T B flex small priceForm logFull logSmall priceSmall priceFull pinW pinB Bragg qParent qFull'.split()


def transform(raw,rate,cap):
    """raw holds uncapped value, trace and gradient. Differentiate the cap."""
    z=np.tanh(raw[:,0]*rate/cap)
    s=(1-z*z)*rate
    norm=np.einsum('ij,ij->i',raw[:,2:],raw[:,2:])
    return np.c_[cap*z,s*(raw[:,1]-(2*rate/cap)*z*norm),s[:,None]*raw[:,2:]]


class Full(Dressed):
    def __init__(self,parent,params):
        super().__init__(parent,params)
        self.rate=float(params['cubic']['rate'])
        assert self.rate>0.
        self.w=self.w/self.rate
        self.offset/=self.rate

    def logratio(self,x):
        return LIM*np.tanh((self.kernel(x)@self.w[0]-self.offset)/LIM)

    def corrections(self,x,order=2):
        a=self.kernel(x,order,self.w)[:,0]
        a[:,0]-=self.offset
        return transform(a,1.,LIM),transform(a,self.rate,CAP)

    def ev(self,x,mode=0):
        x=np.asarray(x).reshape(-1,self.n,2)
        z=self.parent.ev(x,mode)
        j=self.corrections(x,2 if mode else 1)[0]
        z[:,0]+=j[:,0]
        if mode:
            z[:,2]+=j[:,1]
        z[:,5:]+=j[:,2:]
        return z


def state(p,tw):
    d,h=candidate(p,N)[-2:]
    assert sha(Path('day/data',d['parent']+'.json'))==d['digest']
    par=(Gas if p=='G' else Crystal)(N,tw,d['spin'],d['parent'],rs=31)
    assert abs(par.K-K)<1.e-12 and par.tw==tw and not par.domain and par.elastic is None
    return Full(par,d),d,h


def settings(p,tw,i,h,smoke):
    guide=i%2
    seed=(63900000 if smoke else 63000000)+i*100+10*(p=='C')+tw
    return dict(phase=p,tw=tw,n=N,rs=31,rep=i,fit=h,guide=bool(guide),
                seed=seed,shift=seed+10000 if p=='C' else None,
                chains=12,burn=128 if smoke else 4096,count=128 if smoke else 4096,
                step=(.081 if p=='G' else .092)+.002*(i//2),leaps=6+i//2,
                gauss=(.063 if guide else .04/np.sqrt(2)),scale=C,
                code={name:sha(Path(name)) for name in (
                    'flex24/full.py','flex24/angular.py','flex24/angular.cpp',
                    'motion/crystalguide.py','motion/bridge.py','grid/umbrella.py')})


def sample(f,cfg):
    s=f.parent
    m,count=cfg['chains'],cfg['count']
    rng=np.random.Generator(np.random.PCG64DXSM(cfg['seed']))
    x=s.guarded(rng,m)
    z=s.ev(x)
    def target(pos,u):
        result=2*(u[:,0]+f.logratio(pos))
        if cfg['guide']:
            result+=np.log1p(q(u)/C)
        return result
    log=target(x,z)
    assert np.isfinite(log).all()
    X=np.empty((m,count,N,2))
    acc=np.zeros((2,m),dtype=np.int64)
    rev=0.
    for i in range(-cfg['burn'],count):
        v=rng.normal(size=(m,2*N))
        args=cfg['step']*rng.uniform(.84,1.16,(m,1)),cfg['leaps'],C
        y,u,r=leap(s,x,z,v,*args)
        if i in (-cfg['burn'],0,count//2,count-1):
            xr,_,vr=leap(s,y,u,r,*args)
            err=max(np.max(abs(vr-v)),np.max(abs(xr-x)))
            assert err<1.e-6, err
            rev=max(rev,err)
        def accept(y,u,k,ratio):
            attempt=target(y,u)
            lr=attempt-log+ratio
            assert not np.any(np.isnan(lr)|np.isposinf(lr))
            hit=np.log(rng.random(m))<lr
            if i>=0:
                acc[k]+=hit
            x[hit],z[hit],log[hit]=y[hit],u[hit],attempt[hit]
            assert np.all(abs(z[:,1])==1)
        accept(y,u,0,.5*((v-r)*(v+r)).sum(1))
        y=x+rng.normal(size=x.shape)*cfg['gauss']
        accept(y,s.ev(y),1,0.)
        if i>=0:
            X[:,i]=x
    # Check accepted amplitudes against the derivative evaluation of the new state.
    expected=2*f.ev(x,1)[:,0]+(np.log1p(q(z)/C) if cfg['guide'] else 0.)
    np.testing.assert_allclose(log,expected,rtol=0.,atol=1.e-7)
    return X,dict(accept=acc/count,attempts=s.attempts,reverse=rev)


def check(a,b,tol=1.e-7):
    err=float(np.max(abs(a-b)/(1+abs(b))))
    assert err<tol,(err,tol)
    return err


def measure(f,small,X,cfg):
    p=f.parent
    crystal=cfg['phase']=='C'
    guide=cfg['guide']
    x=X.reshape(-1,N,2)
    if crystal:
        a,h=shifts(p,len(x),cfg['shift'])
    out=np.empty((len(x),len(COLUMNS)))
    star=geometry(N)[1]['Bragg']
    tests={}
    for i in range(0,len(x),256):
        sl=slice(i,i+256)
        b=x[sl]
        pin=p.ev(b,2)
        j,s=f.corrections(b)
        norm=lambda v:np.einsum('ij,ij->i',v,v)
        c=q(pin)/C if guide else np.zeros(len(pin))
        raw=np.ones(len(pin))
        w=1/(1+c)
        if crystal:
            half=h[sl,None,:]/2
            mid=b-a[sl,None,None]*half
            m,l,r=p.ev(mid),p.ev(mid-half,1),p.ev(mid+half,1)
            vs=[m,l,r]
            qs=[q(v)/C if guide else np.zeros_like(c) for v in vs]
            check(np.choose(1+a[sl],[qs[1],qs[0],qs[2]]),c)
            w,raw,_=weights([v[:,0] for v in vs],[v[:,1] for v in vs],
                            qs,log_gaussian(p,h[sl]))
        else:
            l=r=pin
        assert (abs(l[:,1]*r[:,1])==1).all() and np.max(abs(w))<=1/.35+1.e-8
        g=j[:,2:]
        price=K*norm(g)
        u=l[:,5:]+r[:,5:]
        t0=(p.kinetic(l)+p.kinetic(r))/2
        t=t0-K*(j[:,1]+np.einsum('ij,ij->i',u,g))-price
        bal=t-K*np.einsum('ij,ij->i',l[:,5:]+g,r[:,5:]+g)
        fullq=norm(pin[:,5:]+g)
        pinbal=-K*(pin[:,2]+j[:,1]+2*fullq)
        E0=t0+pin[:,4]
        smprice=K*norm(s[:,2:])
        bragg=(abs(np.exp(1j*(b@star.T)).mean(1))**2).mean(1)
        out[sl]=np.c_[w,t+pin[:,4],t,bal,E0,E0+smprice,E0+price,
                      j[:,0],s[:,0],smprice,price,1/(1+c),pinbal,bragg,q(pin)/N,fullq/N]
        if not i:
            cols=slice(0,12)
            y=b[cols]
            args=(a[cols],h[cols]) if crystal else ()
            # Independent endpoint calls include all derivatives at each translate.
            right=evaluate(f,y,pin[cols,4],*args)
            base=evaluate(p,y,pin[cols,4],*args)
            tests.update(W=check(raw[cols],right[:,1]),Wparent=check(raw[cols],base[:,1]),
                    T=check(t[cols],right[:,3]),B=check(bal[cols],right[:,4]),
                    Tparent=check(t0[cols],base[:,3]),log=check(f.logratio(y),j[cols,0]),
                    projection=check(right[:,0]-base[:,0],2*j[cols,0]))
            full=f.ev(y,2)
            old=small.ev(y,2)
            np.testing.assert_array_equal(full[:,1],pin[cols,1])
            np.testing.assert_array_equal(old[:,1],pin[cols,1])
            tests.update(pinB=check(pinbal[cols],f.kinetic(full)-K*q(full)),
                        small=check((old-pin[cols])[:,[0,2,*range(5,2*N+5)]],s[cols]))
            if guide and crystal:
                # Check conditional probability using a second evaluation on
                # each complete translated Full state, removing J' to get q_p.
                logs=[]; vals=[]; signs=[]
                for ix in (0,-1,1):
                    v=f.ev(y+(ix-a[cols])[:,None,None]*half[cols],1)
                    logs.append(v[:,0]); signs.append(v[:,1])
                    vals.append(norm(v[:,5:]-g[cols])/C)
                wt=weights(logs,signs,vals,log_gaussian(p,h[cols]))[0]
                tests['guide']=check(w[cols],wt)
    assert np.isfinite(out).all()
    return out.reshape(*X.shape[:2],-1),tests

def analyze(y,seconds):
    d=dict(zip(COLUMNS,y.transpose(2,0,1)))
    w=d['W']
    u=d['logFull']
    v=d['logSmall']
    assert abs(u).max()<=LIM and abs(v).max()<=CAP
    weights=dict(flex=w*np.exp(-2*u),small=w*np.exp(2*(v-u)),pinB=d['pinW'])
    items={k:ratio_rows(d[k],weights.get(k,w)) for k in
           ['E','T','B','flex','small','priceForm','logFull','priceFull','pinB','Bragg']}
    items.update(reverse=ratio_rows(d['E']+d['priceFull'],weights['flex']),
                 hard=ratio_rows(d['qFull']>30,d['pinW']),
                 tail=ratio_rows(d['qParent']>30,d['pinW']))
    forms={k:{k:1} for k in items}
    forms.update(gain={'flex':1,'E':-1},extra={'small':1,'E':-1},
                 gainPrice={'flex':1,'priceForm':-1},extraPrice={'small':1,'priceForm':-1},
                 gainReverse={'reverse':1,'E':-1},smallGain={'flex':1,'small':-1},
                 check={'E':1,'priceForm':-1},checkParent={'reverse':1,'flex':-1})
    r=summarize(items,forms)
    flags=[]
    for k,z in r['stats'].items():
        z['maxBlockSE']=max(z['blocks'].values())
        z['ESSperSecond']=w.size/(z['tau']*seconds) if z['tau']>0 else None
        if k in ('E','gain','extra','B','Bragg','check','checkParent','gainPrice','extraPrice','pinB'):
            for field in ('value','time','start'):
                if field=='value' and k not in ('B','check','checkParent','pinB'):
                    continue
                if abs(z[field][0])>max(1.e-8,3*z[field][1]):
                    flags.append((k,field,z[field]))
            if z['lagLimit']:
                flags.append((k,'lagLimit'))
    for k in ('E','flex','small'):
        z=r['weights'][k]
        if z['ESS']<.25 or z['maxRelative']>100 or z['sign']<.2:
            flags.append((k,'weight',z))
    r.update(flags=flags,localEnergyVariance=d['E'].var(),minmaxLog=[u.min(),u.max()],
             maxQ=d['qFull'].max(),tailVisits=int(np.sum(d['qFull']>30)),
             maxPrice=d['priceFull'].max())
    return r


def name(p,tw,i):
    return f'full{p}{i}1{tw}'


def run(p,tw,i,smoke):
    f,d,h=state(p,tw)
    small=Dressed(f.parent,d)
    cfg=settings(p,tw,i,h,smoke)
    key=name(p,tw,i)
    path=OUTPUT/(key+'.json')
    bank=WORK/(key+'.npz')
    if not smoke and path.exists():
        meta=json.loads(path.read_bytes())
        assert meta['cfg']==cfg and bank.exists()
        return meta
    start=time.monotonic()
    x,proposals=sample(f,cfg)
    sec=time.monotonic()-start
    print(key,'sample',sec,proposals['accept'].mean(1),flush=True)
    motion=_motion(x,key)
    y,checks=measure(f,small,x,cfg)
    elapsed=time.monotonic()-start
    r=analyze(y,elapsed)
    result=dict(cfg=cfg,columns=COLUMNS,checks=checks,proposals=proposals,motion=motion,
                seconds=time.monotonic()-start,sampleSeconds=sec,peakKiB=resource.getrusage(0).ru_maxrss,**r)
    if not smoke:
        tmp=bank.with_suffix('.partial')
        with tmp.open('wb') as g:
            np.savez(g,x=x,rows=y,meta=json.dumps(cfg))
        tmp.replace(bank)
        compact(path,result)
    label='smoke' if smoke else 'result'
    print(key,label,elapsed,*[r['stats'][k]['value'] for k in ('E','gain','extra','B','check')],flush=True)
    return result


def pool(reps,save=True):
    seen=set()
    for p in 'GC':
        for j in candidate(p,N)[3]['jobs']:
            register(j,seen)
        for i in range(5,9):
            for t in (0,1):
                info=json.loads((OUTPUT/f'changemx{p}128r31A{i}1{t}.json').read_bytes())['cfg']['source']
                register(info,seen)
    cards={}
    for i in reps:
        for p in 'GC':
            for t in (0,1):
                key=name(p,t,i)
                d=json.loads((OUTPUT/(key+'.json')).read_bytes())
                c=d['cfg']
                assert c==settings(p,t,i,candidate(p,N)[-1],False)
                ids=d['motion']['chainIDs']
                register(dict(ids=ids,streams=[a for a in (c['seed'],c['shift']) if a is not None]),seen)
                assert len(ids)==12 and d['motion']['minFrequency']>0
                cards[p,i,t]=d
    def arm(p,ii,tt):
        group=[cards[p,i,t] for i in ii for t in tt]
        return {k:combine([(1/len(group),d['stats'][k]) for d in group]) for k in group[0]['stats']}
    out={}
    groups=dict(all=reps,direct=[i for i in reps if i%2==0],guide=[i for i in reps if i%2])
    groups.update({str(i):[i] for i in reps})
    for k,ii in groups.items():
        if not ii:
            continue
        out[k]={}
        for tw,tt in [('both',[0,1]),('10',[0]),('11',[1])]:
            g,c=arm('G',ii,tt),arm('C',ii,tt)
            gap={j:combine([(1,g[j]),(-1,c[j])]) for j in g}
            out[k][tw]=dict(G=g,C=c,gap=gap)
            if tw=='both':
                print(k,*(a['E']['value'] for a in (g,c,gap)),'gain',g['gain']['value'],c['gain']['value'])
    result=dict(pooled=out,seconds=sum(j['seconds'] for j in cards.values()),
                peakKiB=max(j['peakKiB'] for j in cards.values()),
                flags={name(p,t,i):d['flags'] for (p,i,t),d in cards.items() if d['flags']})
    if save:
        compact(OUTPUT/('fullPool'+''.join(map(str,reps))+'.json'),result)
    return result


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['smoke','run','pool'])
    cli.add_argument('reps',type=int,nargs='+',choices=range(4))
    args=cli.parse_args()
    assert len(set(args.reps))==len(args.reps)
    if args.mode=='pool':
        pool(args.reps)
    else:
        for i in args.reps:
            for p in 'GC':
                for tw in range(1 if args.mode=='smoke' else 2):
                    run(p,tw,i,args.mode=='smoke')
