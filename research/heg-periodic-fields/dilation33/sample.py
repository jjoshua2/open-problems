# SPDX-License-Identifier: Apache-2.0
"""New chains at rs=33 for both phases. No updates to other trials' archives."""
from itertools import product
import argparse
import json
import resource
import time
import numpy as np
from trial33 import Trial,RS,OUT,WORK,binary_hashes,source_hashes
from innerdirect import paths as reference_paths,measure
from order import geometry
from umbrella import q,leap
from inspect12 import anchors
from confirm12 import ordinary
from paths import eq,sha,compact,read,enrich
from stats31 import ratio_rows
from uncertainty import _motion

def tag(arm,n,p,t,r):
    return f'{arm}{n}{p}1{t}r{r}'

def config(s,r,smoke=False):
    assert 0<=r<20
    n,t,p=s.n,s.tw,s.phase
    seed=93000000+1000000*smoke+100000*(s.arm=='local')+1000*r+100*(n==128)+10*(p=='C')+t
    return dict(n=n,phase=p,rs=RS,arm=s.arm,tw=t,rep=r,seed=seed,shift=seed+300000 if s.crystal else None,
                guide=r%3!=2,smoke=smoke,step=.093 if s.crystal else .082,leaps=7,
                chains=12,burn=128 if smoke else 4096,count=32 if smoke else 4096,
                models=s.models,source=source_hashes(),binary=binary_hashes(),
                initial=['uniform','ordered'],startSweeps=96)

def order(s,x):
    star=geometry(s.n)[1]['Bragg']
    return np.square(abs(np.exp(1j*x@star.T).mean(1))).mean(1)

def init(s,c):
    # Uniform positions in the simulation cell and a narrow triangular grid.
    # The preliminary plain proposals count as warm-up, never as retained draws.
    p=s.parent
    grid=p.site if s.crystal else p.grid
    def starts(rng,m):
        assert m%2==0
        x=np.empty((m,s.n,2))
        x[::2]=rng.random((m//2,s.n,2))@s.L
        x[1::2]=grid+rng.normal(size=(m//2,s.n,2))*(.115 if s.crystal else .235)
        def log(v):
            z=p.ev(v)
            assert np.all(abs(z[:,1])==1)
            b=2*(z[:,0]+s.logratio(v))
            if c['guide']:
                b+=np.log1p(np.square(z[:,5:]).sum(1)/(3*s.n))
            assert np.isfinite(b).all()
            return b
        h=log(x)
        start=h.copy()
        initial=order(s,x)
        hits=np.zeros(m,dtype=int)
        for _ in range(c['startSweeps']):
            y=x+rng.normal(size=x.shape)*.052
            b=log(y)
            hit=np.log(rng.random(m))<b-h
            x[hit]=y[hit]
            h[hit]=b[hit]
            hits+=hit
        p.attempts=dict(initialLogDensity=start,initialOrder=initial,finalLogDensity=h,accepted=hits)
        return x
    p.guarded=starts

def paths(s,c):
    # Same proposals, random stream and acceptance as innerdirect.paths.
    # Keep per-chain checkpoints during warmup and first half of measurement.
    p=s.parent
    m,b,h=c['chains'],c['burn'],c['count']
    rng=np.random.Generator(np.random.PCG64DXSM(c['seed']))
    x=p.guarded(rng,m)
    z=p.ev(x)
    def target(x,z):
        return 2*(z[:,0]+s.logratio(x))+(np.log1p(q(z)/(3*s.n)) if c['guide'] else 0.)
    log=target(x,z)
    X=np.empty((m,h,s.n,2))
    acc=np.zeros((2,m))
    warm=np.zeros((2,m),dtype=int)
    trace=[]
    rev=0.
    for i in range(-b,h):
        if i+b in (0,1,4,16,64,256,512,b//2,b) or i==h//2:
            trace.append(dict(i=i,order=order(s,x),target=log.copy(),accepted=warm.copy()))
        v=rng.normal(size=z[:,5:].shape)
        args=c['step']*rng.uniform(.84,1.16,(m,1)),c['leaps'],3*s.n
        y,u,r=leap(p,x,z,v,*args)
        if i in (-b,0,h//2,h-1):
            xr,_,vr=leap(p,y,u,r,*args)
            rev=max(rev,float(abs(xr-x).max()),float(abs(vr-v).max()))
            assert rev<1.e-6,rev
        for k in (0,1):
            if k==0:
                ratio=.5*((v-r)*(v+r)).sum(1)
            else:
                y=x+rng.normal(size=x.shape)*.048
                u=p.ev(y)
                ratio=0.
            ll=target(y,u)
            lr=ll-log+ratio
            assert not np.any(np.isnan(lr)|np.isposinf(lr))
            hit=np.log(rng.random(m))<lr
            if i>=0:
                acc[k]+=hit
            else:
                warm[k]+=hit
            x[hit],z[hit],log[hit]=y[hit],u[hit],ll[hit]
        if i>=0:
            X[:,i]=x
    expected=2*s.ev(x,1)[:,0]+(np.log1p(q(z)/(3*s.n)) if c['guide'] else 0.)
    eq(log,expected)
    if c['smoke']:
        ref,info=reference_paths(s,c)
        np.testing.assert_array_equal(ref,X)
        eq(info['accept'],acc/h)
    return X,dict(reverse=rev,accept=acc/h,attempts=p.attempts,checkpoints=trace)

def rhat(z):
    halves=np.concatenate(np.split(z,2,axis=1))
    n=halves.shape[1]
    inner=halves.var(axis=1,ddof=1).mean()
    between=halves.mean(axis=1).var(ddof=1)
    if inner==0:
        return 1. if between==0 else None
    return float(np.sqrt(1-1/n+between/inner))

def effects(u,w):
    assert w.shape==u.shape and w.mean()>0
    value=np.average(u,weights=w)
    return (u-value)*w/w.mean()

def influence(f,y):
    i=np.unravel_index(abs(f).argmax(),f.shape)
    denom=(f*f).sum()
    return dict(index=list(i),row=y[i],maximum=abs(f[i]),squareShare=f[i]**2/denom if denom else 0.,
                rmsByStartAndHalf=[[np.mean(x[a::2]**2)**.5 for x in np.split(f,2,axis=1)] for a in (0,1)])

def stat(y,secs):
    assert y.shape[-1]==10 and np.isfinite(y).all()
    w,e,t,B,old,U,P,br,pin,q=y.transpose(2,0,1)
    R=e-old-P
    assert P.min()>=0 and br.min()>=0
    obs=dict(E=e,T=t,V=e-t,B=B,Bragg=br,price=P,priceForm=old+P,
             weak0=R,weak1=U*R-P,reverse=np.exp(-2*U)*(R+2*P))
    obj={k:ratio_rows(a,w) for k,a in obs.items()}
    obj.update(baseline=ratio_rows(old,w*np.exp(-2*U)),tail=ratio_rows(q>30,pin))
    forms={k:{k:1} for k in obj}
    forms.update(gain={'baseline':1,'E':-1},gainPrice={'baseline':1,'priceForm':-1})
    z=enrich(obj,forms,secs,['B','weak0','weak1','reverse'])
    current=effects(e,w)
    prior=effects(old,w*np.exp(-2*U))
    signed=np.exp(-U)
    z['influence']={k:influence(f,y) for k,f in [('E',current),('B',effects(B,w)),
                     ('gain',prior-current),('gainPrice',prior-effects(old+P,w))]}
    z['splitRhat']={k:rhat(f) for k,f in [('ratio',signed),('weights',w),('E',current),('Bragg',br)]}
    for k,v in z['influence'].items():
        if v['squareShare']>.1:
            z['flags'].append([k,'influence',v['squareShare']])
    for k,v in z['splitRhat'].items():
        if v is None or v>1.01:
            z['flags'].append([k,'splitRhat',v])
    return z

def checks(s,x):
    # Compare signed wavefunction derivatives, exchange, wraps, translation and scale.
    v=s.ev(x,2)
    assert len(x)==1 and abs(v[0,1])==1
    rows=[]
    for j in range(2):
        y=x.copy()
        y[:,0]+=s.L[j]
        rows.append(y)
    y=x.copy()
    y[:,[0,1]]=x[:,[1,0]]
    rows.extend([y,x+s.unit[0],x+s.unit[1]])
    z=s.ev(np.vstack(rows),2)
    np.testing.assert_array_equal(z[:,1]*v[0,1],[-1,(-1)**s.tw,-1,1,1])
    z[2,5:9]=z[2,[7,8,5,6]]
    ind=np.r_[0,2,4:5+2*s.n]
    diff=abs(z[:,ind]-v[:,ind])/(1+abs(v[:,ind]))
    assert diff.max()<1.e-6,diff.max()
    return dict(stencils=ordinary(s,x),symmetry=diff.max(),fusion=s.check(x))

def run(n,p,t,r,arm,smoke):
    key=tag(arm,n,p,t,r)+('test' if smoke else '')
    s=Trial(n,p,t,arm)
    cfg=config(s,r,smoke)
    file=OUT/(key+'.json')
    bank=WORK/(key+'.npz')
    if file.exists():
        a=read(file)
        assert a['cfg']==cfg and (smoke or a['bank']==sha(bank))
        print('reusing verified card',key,flush=True)
        return
    assert not bank.exists()
    tick=time.monotonic()
    init(s,cfg)
    X,info=paths(s,cfg)
    path_t=time.monotonic()-tick
    y,prior=measure(s,cfg,X)
    eval_t=time.monotonic()-tick-path_t
    # Recompute the full shift stream at both ends on every path.
    _,anchor=anchors(s,X,y,cfg)
    test=checks(s,X[1:2,-1]) if smoke else None
    motion=_motion(X,key)
    j=stat(y,time.monotonic()-tick)
    for k,h in prior['stats'].items():
        eq(j['stats'][{'check':'weak0','Wide':'baseline'}.get(k,k)]['value'],h['value'])
    if not smoke:
        tmp=bank.with_suffix('.partial')
        with tmp.open('xb') as f:
            np.savez(f,x=X,rows=y,meta=json.dumps(cfg))
        tmp.replace(bank)
    card=dict(**j,key=key,cfg=cfg,bank=None if smoke else sha(bank),info=info,motion=motion,
              sampleSeconds=path_t,evalSeconds=eval_t,point=prior['maxPointError'],
              tests=test,anchor=anchor,seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(file,card)
    print(key,round(card['seconds'],1),*[j['stats'][k]['value'] for k in ('E','B','gainPrice')],j['flags'],flush=True)

def load(arm,n,p,t,r):
    key=tag(arm,n,p,t,r)
    file=OUT/(key+'.json')
    bank=WORK/(key+'.npz')
    a=read(file)
    assert a['key']==key and a['bank']==sha(bank)
    assert a['cfg']==config(Trial(n,p,t,arm),r)
    with np.load(bank,allow_pickle=False) as data:
        assert json.loads(data['meta'].item())==a['cfg']
        x,y=data['x'],data['rows']
    assert x.shape==(12,4096,n,2) and y.shape==(12,4096,10)
    assert x.dtype==y.dtype==np.float64 and np.isfinite(y).all()
    assert a['motion']==_motion(x,key)
    return x,y,a

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('arm',choices=('carry','local'))
    ap.add_argument('rep',type=int)
    ap.add_argument('sizes',type=int,nargs='+',choices=(64,128))
    ap.add_argument('--production',action='store_true')
    args=ap.parse_args()
    for n,p,t in product(args.sizes,'GC',(0,1)):
        run(n,p,t,args.rep,args.arm,not args.production)
