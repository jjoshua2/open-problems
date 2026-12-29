# SPDX-License-Identifier: Apache-2.0
"""Frozen equal-step controls and expanded density trials, with local parity tests."""
import argparse
import os
import subprocess
import sys
import time
import numpy as np
from base21 import (Path,SRC,TMP,OUT,N,RS,L,K,Parent,bank,base,engine,freeze,
                    compact,sha,read,eq,json)
from control import points,check

TR=SRC/'train'
HERE=TMP/'density'
LABELS=['refit','star','fine','together','deeper','star2','refit2','together2','fine2',
        'annular','annular2','restrained','restrained2','regular','regular2']
SEED=21032000
FLAGS=['--iters','60','--nw','2048','--burn','100','--clip','.2','--fast','.15']


def command(*args):
    # libgomp may bind the caller to the first place. A nested worker would
    # inherit a one-CPU mask even with four OMP places in its environment.
    ids=os.environ['HEG_CORES']
    assert len(set(map(int,ids.split(','))))==4
    return ['taskset','-c',ids,sys.executable,'-u',*args]


def starts():
    parent=Parent()
    x,_,d=bank('parent0')
    assert d['cfg']['ids']==parent.ids
    pts=RS*(x[:,16::32]%L).reshape(-1,N*2)
    assert pts.shape==(2048,42)
    return parent,dict(x=pts,tau=np.float64(48.),instance=json.dumps(parent.model.instance),
                       **{'p_'+k:v for k,v in parent.p.items()})


def star(d,c):
    p={k[2:]:v for k,v in d.items() if k.startswith('p_')}
    assert 'lattice' not in p and 'ramp' not in p and not p['f'].size
    k=np.rint(c.k*c.box/(2*np.pi)).astype(int)
    h2=(k*k).sum(1)
    shells=np.array([17,20,25,26])
    assert min(shells)>np.unique(h2)[len(p['c'])-1]
    mask=np.isin(h2,shells)
    star=np.searchsorted(shells,h2[mask])
    np.testing.assert_array_equal(np.bincount(star),[4,4,6,4])
    r=len(p['top'])
    return dict(d,p_order=np.c_[c.k[mask],np.ones(len(star))],p_star=star,
                p_f=np.zeros((r+1,4,3)),p_m=np.zeros((r,4,3)))


def verify_start(parent,d):
    p={k[2:]:v for k,v in d.items() if k.startswith('p_')}
    e=engine.Engine(parent.model.instance,p)
    x=d['x'][:64]
    def same(a,b):
        return np.max(abs(a-b)/(1+abs(b)))
    old=parent.model.energy(parent.p,x)
    new=e.energy(p,x)
    z=parent.model.run(parent.p,x,1)
    v=e.run(p,x,2)
    err=[same(a,b) for a,b in zip(old,new)]+[same(z[2],v[2])]
    assert max(err)<2.e-7 and np.all(old[2]==new[2]),err
    ctrl=dict(size=e.size,zero=err)
    if p['f'].size:
        rng=np.random.default_rng(21032098)
        direction=np.zeros(e.size)
        for name in ['f','m']:
            w=e.where[name]
            direction[w]=rng.normal(size=w.stop-w.start)
        raw=e.flat(p)
        h=1.e-6
        lo,hi=[e.run(e.unflat(raw+j*h*direction,p),x)[0] for j in (-1,1)]
        delta=v[3]@direction
        np.testing.assert_allclose((hi-lo)/(2*h),delta,rtol=5.e-6,atol=2.e-5)
        ctrl.update(slope=same((hi-lo)/(2*h),delta),slopeRMS=np.sqrt(np.mean(delta**2)))
    print(ctrl,flush=True)
    return ctrl


def training(key):
    i=LABELS.index(key)
    HERE.mkdir(exist_ok=True)
    path=HERE/(key+'.npz')
    assert not path.exists() and not (OUT/(key+'.npz')).exists()
    parent,d=starts()
    architecture=key.rstrip('2')
    src=HERE/(key+'start.npz')
    if architecture in ('fine','together','deeper','annular','regular'):
        mod='grow.py' if architecture=='deeper' else 'finer.py'
        a,b=[HERE/(key+f'{h}.npz') for h in ('init','grown')]
        np.savez(a,**d)
        args=command(str(TR/mod),str(a),str(b))+(['--round'] if mod=='grow.py' else [])
        subprocess.run(args,check=True)
        with np.load(b,allow_pickle=False) as raw:
            d=dict(raw)
    if architecture in ('star','together','annular','regular','restrained'):
        d=star(d,parent.model.cell)
    np.savez(src,**d)
    ctrl=verify_start(parent,d)
    seed=SEED+i
    runner=TR/'train.py'
    options=list(FLAGS)
    if architecture in ('annular','restrained','regular'):
        options+=['--wall','.3','--guide','.5']
    if architecture=='annular':
        from tied import check as test_tie,patch
        import shutil
        p={k[2:]:v for k,v in d.items() if k.startswith('p_')}
        ctrl['tie']=test_tie(engine.Engine(parent.model.instance,p),p,d['x'])
        print('radial constraints',ctrl['tie'],flush=True)
        runner=TR/(key+'train.py')
        shutil.copyfile('window21/tied.py',TR/'tied.py')
        patch(TR/'train.py',runner)
    ctrl['trainer']=sha(runner)
    args=command(str(runner),str(src),str(path),*options,'--seed',str(seed))
    tick=time.monotonic()
    with (HERE/(key+'.log')).open('x') as log:
        subprocess.run(args,stdout=log,check=True)
    sec=time.monotonic()-tick
    freeze(key,path.relative_to(TMP))
    with np.load(path,allow_pickle=False) as f:
        log=f['log']
        assert log.shape==(60,2)
    print(key,'training seconds',sec,'last train only',log[-1],flush=True)
    s=Parent(key)
    compact(OUT/(key+'train.json'),dict(ctrl=ctrl,start=sha(src),seconds=sec,args=args[5:],
             ids=s.ids,warmSource=read(OUT/'parent0.json')['bank'],log=log,
             tools={k:sha(TR/k) for k in ('finer.py','grow.py','engine.py','train.py')}))
    check(s,points('pilot1'),s.evaluate,key)


def newbank(key,r):
    s=Parent(key)
    if key!='rounds':
        assert s.ids==read(OUT/(key+'train.json'))['ids']
    assert 0<=r<10
    i=(['rounds']+LABELS).index(key)
    # First two are for model selection, then longer untouched blocks.
    base(s,key+'draw'+str(r),21100000+100*i+r,r%2,1024 if r<2 else 2048,
         1024 if r<2 else 2048,64)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',choices=['train','test','both'])
    ap.add_argument('keys',nargs='+')
    ap.add_argument('--reps',nargs='+',type=int,default=[0,1])
    args=ap.parse_args()
    for key in args.keys:
        if args.mode!='test':
            training(key)
        if args.mode!='train':
            for r in args.reps:
                newbank(key,r)
