# SPDX-License-Identifier: Apache-2.0
"""One split-force update. Each parent, twist, split gets the same budget."""
import argparse
from itertools import product
from pathlib import Path
import time
import resource
import numpy as np
import train
from innerfit import scalar
from trial33 import Trial,RS,RESCAP,OUT
from sample import load,sha,compact,read,eq

NF=10
STRIDE=64
train.RIDGE=.003
train.SD_MAX=.08

def weights(w):
    assert w.sum()>0.
    return dict(sign=w.sum()/abs(w).sum(),fraction=w.mean()**2/np.mean(w*w),
                maxNormalized=abs(w).max()/w.sum(),sum=w.sum(),count=w.size)

def force(a,x,y):
    w,e,log,price=y.transpose(2,0,1)[[0,1,5,6]]
    k=len(a.labels)
    assert x.shape[:2]==w.shape==(NF,4096)
    e=e+29100.
    sums=np.zeros((NF,2+2*k))
    for i in range(NF):
        for j in range(0,4096,1024):
            sl=slice(j,j+1024)
            z=a(x[i,sl])
            w0=w[i,sl]
            e0=w0*e[i,sl]
            sums[i]+=np.r_[w0.sum(),e0.sum(),w0@z,e0@z]
    def ratio(z):
        assert (z[...,0]>0).all()
        r=z/z[...,:1]
        mean=r[...,2:k+2]
        return mean,r[...,k+2:]-r[...,1:2]*mean
    avg,b=ratio(sums.sum(0))
    _,leave=ratio(sums.sum(0)-sums)
    slope=np.average((e-np.average(e,weights=w))*log,weights=w)
    return dict(b=b,avg=avg,diff=(leave-leave.mean(0))*np.sqrt((NF-1)/NF),
                price=np.average(price,weights=w),slope=slope,quality=weights(w))

def metric(a,x,y,K):
    # Two independent chains. Keep both starts and the same stride in every stratum.
    j=slice(STRIDE//2,None,STRIDE)
    w=y[:,j,0].ravel()
    z=x[:,j].reshape(-1,a.n,2)
    assert len(w)==len(z)==128
    k=len(a.labels)
    G=np.zeros((k,k))
    D=np.zeros(k)
    vals=[]
    for i in range(0,len(z),16):
        sl=slice(i,i+16)
        v=a(z[sl],1)
        vals.append(v[:,:,0].copy())
        grad=v[:,:,2:].transpose(0,2,1).copy()
        g=grad.reshape(-1,k)
        G+=(grad*w[sl,None,None]).reshape(-1,k).T@g
        D+=np.einsum('ijk,ijk,i->k',grad,grad,abs(w[sl]))
    return dict(G=G*(K/w.sum()),D=D*(K/abs(w).sum()),X=np.concatenate(vals),w=w,quality=weights(w))

def run(n,p):
    start=time.monotonic()
    dest=OUT/f'fit{n}{p}.json'
    controls=dict(n=n,phase=p,rs=RS,nForce=NF,stride=STRIDE,ridge=train.RIDGE,sd=train.SD_MAX,cap=RESCAP,
                  code={f:sha(Path(f)) for f in ('dilation33/fit.py','flex24/train.py','flex24/innerfit.py')})
    if dest.exists():
        saved=read(dest)
        assert all(saved[k]==v for k,v in controls.items())
        for v in saved['jobs']:
            assert sha(OUT/(v['key']+'.json'))==v['source']
        print('reuse',dest,flush=True)
        return
    state=Trial(n,p,0)
    a=state.basis
    M,F,hits,trace=[],[[],[]],set(),[]
    for r,t in product((0,1),repeat=2):
        x,y,c=load('carry',n,p,t,r)
        assert c['cfg']['guide'] and c['cfg']['models']==state.models
        ids=c['motion']['chainIDs']
        assert len(set(ids)-hits)==12
        hits.update(ids)
        f=force(a,x[:NF],y[:NF])
        m=metric(a,x[NF:],y[NF:],state.K)
        F[r].append(f)
        M.append(m)
        trace.append(dict(key=c['key'],source=sha(OUT/(c['key']+'.json')),
                          metric=m['quality'],force=f['quality']))
        print(n,p,r,t,time.monotonic()-start,flush=True)
    sol=train.solve(M,F,len(a.labels))
    compare=scalar(F)
    # Check the contracted kinetic form and its normalization independently.
    v=np.asarray(sol['w'])[None,:]
    z=x[NF:,STRIDE//2::STRIDE].reshape(-1,n,2)
    u=a(z,1,v)[:,0]
    eq(u[:,0],M[-1]['X']@v[0])
    check=state.K*np.average((u[:,2:]**2).sum(1),weights=M[-1]['w'])
    price=v[0]@M[-1]['G']@v[0]
    eq(price,check,1.e-8)
    compact(dest,dict(**controls,models=state.models,jobs=trace,fit=sol,scalar=compare,
                      priceError=check-price,seconds=time.monotonic()-start,
                      peakKiB=resource.getrusage(0).ru_maxrss))
    print(n,p,[sol[k] for k in ('signal','signalSE','rate','prediction','naivePrediction')],compare,flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('sizes',type=int,nargs='+',choices=(64,128))
    for n,p in product(ap.parse_args().sizes,'GC'):
        run(n,p)
