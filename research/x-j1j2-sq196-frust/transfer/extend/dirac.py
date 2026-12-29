"""Separate transfer screens on projected Dirac states from the earlier study."""
import argparse, json
from pathlib import Path
import numpy as np
import pair, geometry
from extend import tri, linear
from extend.prepare import check
from run import sample
from project import project

def params(L):
    if L==10:
        c,_=tri.dirac(10,10,.125)
        name='tri-10x10-0.125'
        t=.25
    else:
        c=pair.dirac(L,L)
        name=f'kagome-{L}x{L}_{c.N}'
        t=.2
    K=check(name)
    n=c.N
    assert np.array_equal(K[c.bi,c.bj],c.J) and K.sum()==2*c.J.sum()
    rng=np.random.default_rng(46271)
    r=c.start(128,441)
    u=np.where(r>0)[1].reshape(len(r),-1)
    d=np.where(r<0)[1].reshape(len(r),-1)
    def rank_issues():
        s=np.linalg.svd(c.f[u[:,:,None],d[:,None,:]],compute_uv=False)
        return (s[:,-1]<1e-12).sum()
    before=rank_issues()
    if L!=10:
        # A different, explicitly perturbed state. Hold it fixed across both
        # methods. The sharp kagome projector has multi-rank defects.
        A=rng.normal(size=(n,n))
        c.f=c.f+1e-4*(A+A.T)/np.sqrt(2)
    after=rank_issues()
    print(name,'near-singular starts in 128',before,after,flush=True)
    assert after==0
    x,o,a,_=c.run(c.start(16,621),pair.HOST,4261,200,128,2,full=0,mode=0)
    assert np.isfinite(o).all()
    m=o[...,0].mean()
    q=1.5*np.median(o[...,1])
    w=o[...,0].var()
    if L==10:
        m,q=-50.141771279647564,52.733167402458164
    state=Path('extend/'+name+'.npz')
    tw=np.array([.37,m,q,.033,w,.2,0.,1e-9])
    data=dict(name=name,x=x,f=c.f,tw=tw,oldtw=pair.factor(t,m,q))
    if state.exists():
        for k,v in data.items(): np.testing.assert_array_equal(np.load(state)[k],v)
    else:
        with state.open('xb') as f:
            np.savez_compressed(f,**data)
    p=linear.measure(state,256 if n<192 else 128,719493)
    print(name,'switched',linear.report(p)['all'],flush=True)
    return name,state

def measure(name,state,seed,prefix,steps,a,b):
    path=f'out/{prefix}-{name}-{seed}.npz'
    sample(argparse.Namespace(state=str(state),out=path,seed=seed,mix=.05,
            steps=steps,chains=16,burn=96,thin=2,scale=a,quadratic=b,trap=None,reference=False))
    return path

if __name__=='__main__':
    import sys
    for L in list(map(int,sys.argv[1:])) or [4,10,6,8]:
        name,state=params(L)
        train=measure(name,state,719499,'fit',96,.8,.64)
        # Fix a residual penalty of 0.1 for all four pilots. Use separate
        # unweighted chains for the actual comparison. These are screens.
        r=next(r for r in project(train) if r[0]==.1)
        np.testing.assert_array_less(0.,r[1:3])
        print(name,'projection',r,flush=True)
        for seed in (719501,719519):
            measure(name,state,seed,'test',256 if L!=8 else 128,float(r[1]),float(r[2]))
