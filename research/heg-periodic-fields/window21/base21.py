# SPDX-License-Identifier: Apache-2.0
"""Physical units and fixed fresh sampler for the 21-polarized-electron square."""
from pathlib import Path
import json
import sys
import resource
import time
import numpy as np

from paths import read,sha,eq,enrich,compact
from stats31 import ratio_rows
from umbrella import leap,q
from uncertainty import _motion

OUT=Path('window21/data')
TMP=Path('work/window21')
SRC=TMP/'rounds'
sys.path.insert(0,str((SRC/'train').resolve()))
import engine
assert Path(engine.__file__).resolve()==(SRC/'train/engine.py').resolve()

N=21
RS=30
L=np.sqrt(np.pi*N)
K=5.e5/(N*RS**2)
C=3*N
FINGERPRINT='eb84c4720583c78ccd9aa7df274e7402cdffd0cc58cd8dc2a8d617b351c7b310'


def verify():
    for line in (TMP/'source.sha256').read_text().splitlines():
        h,f=line.split()
        assert sha(SRC/f)==h
    assert sha(OUT/'instance30.json')==FINGERPRINT


def freeze(key,source):
    verify()
    file=OUT/(key+'.npz')
    with np.load(TMP/source,allow_pickle=False) as archive:
        assert json.loads(archive['instance'].item())==read(OUT/'instance30.json')
        p={k[2:]:archive[k] for k in archive if k.startswith('p_')}
        if key=='rounds':
            assert archive['log'].shape==(60,2)
    assert all(v.dtype!=np.float32 and np.isfinite(v).all() for v in p.values())
    if file.exists():
        with np.load(file,allow_pickle=False) as d:
            assert set(d.files)==set(p)
            for k in p:
                np.testing.assert_array_equal(p[k],d[k])
    else:
        np.savez(file,**p)
    print(key,sha(file),flush=True)


class Parent:
    def __init__(self,key='rounds'):
        verify()
        self.key=key
        self.file=OUT/(key+'.npz')
        with np.load(self.file,allow_pickle=False) as a:
            self.p={k:a[k] for k in a}
        self.model=engine.Engine(read(OUT/'instance30.json'),self.p,'double')
        m=self.model
        assert (m.rs,m.n,m.nup,m.dim)==(RS,N,N,2)
        eq(m.cell.box,L)
        self.ids=[sha(self.file),sha(TMP/'source.sha256'),FINGERPRINT]
        self.extra=None

    def ev(self,x):
        log,sign,g,_=self.model.run(self.p,RS*x.reshape(len(x),-1),1)
        assert np.isfinite(log).all() and np.isfinite(g).all() and np.all(abs(sign)==1)
        z=np.zeros((len(log),2*N+5))
        z[:,0],z[:,1],z[:,5:]=log,sign,g*RS
        return z

    def evaluate(self,x):
        e,la,sg,tr,g2=self.model.energy(self.p,RS*x.reshape(len(x),-1))
        z=self.ev(x)
        eq(la,z[:,0])
        eq(sg,z[:,1])
        np.testing.assert_allclose(g2,q(z),rtol=1.e-9,atol=2.e-7)
        return z,e*(1.e6/N),-K*(tr+g2)

    def log(self,x):
        return self.ev(x)[:,:2]


def guarded(s,rng,m):
    # Independently permuted nearly uniform sites vs broad, disordered starts.
    a=np.stack(np.meshgrid(np.arange(5),np.arange(5)),axis=-1).reshape(25,2)*L/5.
    x=np.zeros((m,N,2))
    count=np.zeros(m,int)
    ids=np.arange(m)
    for _ in range(1000):
        y=np.array([(rng.permutation(a)[:N]+rng.normal(size=(N,2))*.235) if i%2 else
                    rng.uniform(0,L,(N,2)) for i in ids])
        z=s.ev(y)
        ok=(abs(z[:,5:]).max(1)<17)&(q(z)<24*N)
        count[ids]+=1
        x[ids[ok]]=y[ok]
        ids=ids[~ok]
        if not len(ids):
            return x,count
    raise RuntimeError('Could not obtain both finite start strata')


def sample(s,cfg):
    m,b,h=cfg['chains'],cfg['burn'],cfg['count']
    rng=np.random.Generator(np.random.PCG64DXSM(cfg['seed']))
    x,tries=guarded(s,rng,m)
    z=s.ev(x)
    def value(x,z):
        y=2*z[:,0]
        if s.extra is not None:
            y+=2*s.extra(x)
        if cfg['guide']:
            y+=np.log1p(q(z)/C)
        return y
    log=value(x,z)
    acc=np.zeros((2,m))
    X=np.empty((m,h,N,2))
    rev=0.
    for i in range(-b,h):
        v=rng.normal(size=z[:,5:].shape)
        step=cfg['step']*rng.uniform(.84,1.16,(m,1))
        args=(step,cfg['leaps'],C)
        y,u,r=leap(s,x,z,v,*args)
        if i in (-b,0,h//2,h-1):
            back,_,v1=leap(s,y,u,r,*args)
            rev=max(rev,abs(x-back).max(),abs(v1-v).max())
            assert rev<1.e-5,rev
        for k in (0,1):
            if k:
                y=x+rng.normal(size=x.shape)*.085
                u=s.ev(y)
                logprop=0.
            else:
                logprop=.5*((v-r)*(v+r)).sum(1)
            trial=value(y,u)
            lr=trial-log+logprop
            assert np.isfinite(lr).all()
            good=np.log(rng.random(m))<lr
            if i>=0:
                acc[k]+=good
            x[good],z[good],log[good]=y[good],u[good],trial[good]
        if i>=0:
            X[:,i]=x
    eq(value(x,s.ev(x)),log,2.e-6)
    return X,dict(reverse=rev,tries=tries,accept=acc/h)


def settings(s,seed,g,burn,count,m,step=.119,leaps=6):
    assert m%2==0 and m>=8 and burn>0 and count>=16
    return dict(seed=seed,guide=bool(g),burn=burn,count=count,chains=m,leaps=leaps,step=step,
          phase=s.key,ids=s.ids,rs=RS,n=N,code={f:sha(Path(f)) for f in (
          'window21/base21.py','grid/umbrella.py','range12/paths.py','guide31/stats31.py')})


def save(key,cfg,X,y,card):
    file=TMP/(key+'.npz')
    tmp=file.with_suffix('.partial')
    with tmp.open('wb') as f:
        np.savez(f,x=X,rows=y,meta=json.dumps(cfg))
    tmp.replace(file)
    compact(OUT/(key+'.json'),dict(**card,cfg=cfg,bank=sha(file),key=key,
                                  peakKiB=resource.getrusage(0).ru_maxrss))


def retained(key,cfg):
    file=OUT/(key+'.json')
    if file.exists():
        j=read(file)
        assert j['cfg']==cfg and sha(TMP/(key+'.npz'))==j['bank']
        return j
    return None


def bank(key,positions=True):
    d=read(OUT/(key+'.json'))
    cfg=d['cfg']
    for path,h in cfg['code'].items():
        assert sha(Path(path))==h
    file=TMP/(key+'.npz')
    assert sha(file)==d['bank']
    with np.load(file,allow_pickle=False) as a:
        assert json.loads(a['meta'].item())==cfg
        y=a['rows']
        assert y.dtype==np.float64 and y.shape[:2]==(cfg['chains'],cfg['count']) and np.isfinite(y).all()
        x=a['x'] if positions else None
        if positions:
            assert x.dtype==np.float64 and _motion(x,key)==d['motion']
    return x,y,d


def base(s,key,seed,guide,burn=1024,count=1024,m=64,step=.119):
    cfg=settings(s,seed,guide,burn,count,m,step)
    if retained(key,cfg):
        return
    tick=time.monotonic()
    X,info=sample(s,cfg)
    gen=time.monotonic()-tick
    chunks=[]
    pts=X.reshape(-1,N,2)
    for i in range(0,len(pts),512):
        z,e,T=s.evaluate(pts[i:i+512])
        g=q(z)
        w=1/(1+g/C) if guide else np.ones(len(g))
        chunks.append(np.c_[w,e,T,T-K*g,g/N,z[:,:2],z[:,5:]])
    y=np.concatenate(chunks).reshape(m,count,-1)
    assert y.shape==(m,count,7+2*N) and np.isfinite(y).all()
    w,e,T,B,gn=y[:,:,:5].transpose(2,0,1)
    obj={k:ratio_rows(v,w) for k,v in dict(E=e,T=T,B=B,V=e-T,tail=gn>30).items()}
    d=enrich(obj,{k:{k:1} for k in obj},time.monotonic()-tick,['B'])
    card=dict(**d,seconds=time.monotonic()-tick,sampleSeconds=gen,info=info,motion=_motion(X,key),
              runs=int((np.diff(np.pad((gn>30).astype(int),((0,0),(1,0))),axis=1)>0).sum()),
              maxq=gn.max())
    save(key,cfg,X,y,card)
    print(key,round(card['seconds'],1),info['accept'].mean(1),d['stats']['E']['value'],
          d['stats']['B']['value'],d['flags'],flush=True)


if __name__=='__main__':
    import argparse
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('stage',choices=['freeze','pilot','carry','fit','test','extra'])
    opt=ap.parse_args()
    if opt.stage=='freeze':
        freeze('carry','P/start.npz')
        freeze('rounds','P/train.npz')
    elif opt.stage=='pilot':
        for g in (0,1):
            base(Parent(),f'pilot{g}',21030000+g,g,128,128,24)
    elif opt.stage=='carry':
        for g in (0,1):
            base(Parent('carry'),f'carry{g}',21030010+g,g,512,512,32)
    else:
        for i in dict(fit=range(3),test=range(3,5),extra=range(5,7))[opt.stage]:
            base(Parent(),f'parent{i}',21030100+i,i%2)
