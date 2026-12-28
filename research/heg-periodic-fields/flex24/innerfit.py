# SPDX-License-Identifier: Apache-2.0
"""One additional variational factor on the shorter radial scale in inner.md."""
import time
import resource
from pathlib import Path
import numpy as np

from angular import CAP
from train import K, OUTPUT, compact, solve, sha
from wide import Wide, check
from onpath import bank

S=.72


class Inner(Wide):
    def __init__(self):
        super().__init__(128)
        self.original=self.cell.copy()
        self.cell/=S
        self.inv*=S
        self.bg*=S**2

    def __call__(self,x,order=0,w=None):
        v=super().__call__(x/S,order,w)
        if order:
            v[:,:,2:]/=S
            if order==2:
                v[:,:,1]/=S**2
        return v


def midpoint(a,p,t):
    x,y,id=bank(31,p,2,t,True)
    z=(2*np.arange(32)+1)*64
    w=y[:,z,0].ravel()
    assert np.mean(w)>0
    v=x[:,z].reshape(-1,128,2)
    g=0.
    diag=0.
    values=[]
    for j in range(0,len(v),24):
        sl=slice(j,j+24)
        raw=a(v[sl],1)
        values.append(raw[:,:,0].copy())
        grad=raw[:,:,2:].transpose(0,2,1).copy()
        weighted=w[sl,None,None]*grad
        g=g+weighted.reshape(-1,len(a.labels)).T@grad.reshape(-1,len(a.labels))
        diag=diag+np.einsum('ijk,ijk->k',np.abs(w[sl,None,None])*grad,grad)
    return dict(G=g*(K/w.sum()),D=diag*(K/abs(w).sum()),X=np.concatenate(values),w=w,info=id)


def cov(a,p,i,t):
    x,y,id=bank(31,p,i,t,True)
    k=len(a.labels)
    w=y[:,:,0]
    e=y[:,:,1]+30960.
    j=y[:,:,7]
    price=np.average(y[:,:,10],weights=w)
    slope=np.average(j*(e-np.average(e,weights=w)),weights=w)
    sums=np.zeros((12,2+2*k))
    for h in range(12):
        for u in (0,2048):
            sl=slice(u,u+2048)
            v=a(x[h,sl])
            r=w[h,sl]
            g=e[h,sl]*r
            sums[h]+=np.r_[r.sum(),g.sum(),r@v,g@v]
    def f(z):
        assert np.all(z[...,0]>0)
        mean=z/z[...,:1]
        avg=mean[...,2:2+k]
        return avg,mean[...,2+k:]-mean[...,1:2]*avg
    avg,b=f(sums.sum(0))
    _,leave=f(sums.sum(0)-sums)
    return dict(avg=avg,b=b,diff=(leave-leave.mean(0))*np.sqrt(11/12),
                info=id,price=price,slope=slope)


def scalar(forces):
    a,b=[np.mean([f['slope'] for f in group]) for group in forces]
    price=np.mean([f['price'] for f in sum(forces,[])])
    # A=<(grad J0)^2>K is scalar. For g=(a+b)/2, multiply
    # -g/A by the positive part of a*b/(g*g) and clip.
    g=(a+b)/2
    rate=max(0.,a*b/(g*g)) if g else 0.
    assert price>0
    delta=np.clip(-g/price*rate,-.5,.5)
    return dict(slope=[a,b],price=price,rate=rate,delta=delta,
                prediction=-2*g*delta-price*delta**2)


def controls(a,p,fit):
    x=bank(31,p,2,0,True)[0][:2,128].copy()
    x[1,0]=x[1,1]
    v=np.array(fit['w'])[None,:]
    c=fit['offset']
    raw=a(x,2,v)
    first=a(x,1,v)
    err=dict(values=check(raw[:,:,0],a(x)@v.T),
             gradients=check(raw[:,:,2:],first[:,:,2:]),
             contact=check(raw[1,:,2:4],raw[1,:,4:6]),
             perm=check(raw[:,:,0],a(x[:,::-1]+1.2)@v.T),
             wrap=check(raw[:,:,0],a(x+np.arange(128)[:,None]%2*a.original[0])@v.T))
    Z,norm=a.correction(x,v,[c],2)
    check(norm,(Z[:,:,2:]**2).sum(2))
    err['trace']=[]
    d=np.eye(256).reshape(-1,128,2)
    for h in (.001,.0005):
        def value(x):
            return (CAP*np.tanh((a(x)@v.T-c)/CAP)).ravel()
        l,m,r,s=[value(x[0]+j*h*d) for j in (-2,-1,1,2)]
        g=(l-8*m+8*r-s)/(12*h)
        tr=(-l+16*m-30*Z[0,0,0]+16*r-s).sum()/(12*h*h)
        err['trace'].append(dict(h=h,gradient=check(g,Z[0,0,2:],3.e-6),trace=check(tr,Z[0,0,1],4.e-5)))
    return err


def fit(p):
    start=time.monotonic()
    a=Inner()
    metrics=[midpoint(a,p,t) for t in [0,1]]
    print(p,'metric',time.monotonic()-start,flush=True)
    forces=[]
    for i in (0,1):
        row=[]
        for t in [0,1]:
            row.append(cov(a,p,i,t))
            print(p,'force',i,t,time.monotonic()-start,flush=True)
        forces.append(row)
    sol=solve(metrics,forces,len(a.labels))
    compare=scalar(forces)
    tests=controls(a,p,sol)
    saved=dict(phase=p,n=128,rs=31,scale=S,cap=CAP,
        code={f:sha(Path(f)) for f in ('flex24/innerfit.py','flex24/train.py','flex24/wide.py',
                'flex24/wide.cpp','flex24/angular.py','flex24/angular.cpp')},
        wide=sha(OUTPUT/('wide'+p+'.json')),tests=tests,fit=sol,scalar=compare,
        jobs=[j['info'] for j in metrics+sum(forces,[])],
        seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUTPUT/f'inner{p}.json',saved)
    print(p,'inner',sol['prediction'],sol['signal'],sol['signalSE'],sol['rate'],compare,tests,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    for phase in 'GC':
        fit(phase)
