# SPDX-License-Identifier: Apache-2.0
"""Replay high-influence observations. No conditioning of any energy on this test."""
from pathlib import Path
from itertools import product
import time
import resource
import argparse
import numpy as np
import bridge
from sample import load,read,sha,compact,eq,effects,tag
from trial33 import Trial,OUT
from bounded import MASS

def derivative(s,x):
    """Independent traces of signed wavefunctions before and after the last layer."""
    base=s.parent.ev(x,2)
    assert abs(base[0,1])==1
    layers=s.layers(x,2)
    cols=[s.dress(base,sum(layers[:i])) for i in (-1,len(layers))]
    exact=[float(s.kinetic(z)[0]) for z in cols]
    def logs(y):
        u=s.basis(y)@s.W.T-s.center
        z=s.caps*np.tanh(u/s.caps)
        return np.stack([z[:,:-1].sum(1),z.sum(1)],axis=1)
    ref=logs(x)
    st=[]
    trials=[]
    for h in (.002,.001,.0005):
        delta=np.eye(2*s.n).reshape(-1,s.n,2)*h
        y=x+np.concatenate([i*delta for i in (-2,-1,1,2)])
        z=np.concatenate([s.parent.ev(v) for v in np.array_split(y,8)])
        r=(z[:,1]*base[0,1])[:,None]*np.exp((z[:,0]-base[0,0])[:,None]+logs(y)-ref)
        a,b,c,d=np.split(r,4)
        g=(a-8*b+8*c-d)/(12*h)
        trace=(-a+16*b-30+16*c-d).sum(0)/(12*h*h)
        target=np.stack([v[0,5:] for v in cols],axis=1)
        err=abs(target-g)/(1+abs(target))
        st.append(dict(h=h,grad=err.max(0),kineticError=-s.K*trace-exact,
                       signCrossings=int(np.count_nonzero(r[:,0]<0))))
        trials.append((g,-s.K*trace))
    return dict(logabs=base[0,0],sign=base[0,1],exact=exact,stencils=st),trials

def verify(s,c,x,y,i,j):
    X=x[i,j][None]
    _,e,T,B,prior,U,price,br,pin,q=y[i,j]
    # Use the preserved flattened draw number, including rejected steps.
    if s.crystal:
        a,h=bridge.shifts(s.parent,np.prod(x.shape[:2]),c['shift'])
        k=i*x.shape[1]+j
        m=X-a[k]*h[k]/2
        left,right=m-h[k]/2,m+h[k]/2
        ref=[s.parent.ev(v) for v in (m,left,right)]
        l,r=[u[0,0] for u in ref[1:]]
        logs=np.array([2*u[0,0] for u in ref])
        logs[0]+=np.log(MASS)+bridge.log_gaussian(s.parent,h[k:k+1])[0]
        logs[1:]+=np.log((1-MASS)/2)
        if c['guide']:
            logs+=np.log1p([(v[0,5:]@v[0,5:])/(3*s.n) for v in ref])
        w=ref[1][0,1]*ref[2][0,1]*np.exp(l+r-np.logaddexp.reduce(logs))
    else:
        left=right=X
        v=s.parent.ev(X)[0,5:]
        w=1/(1+v@v/(3*s.n)) if c['guide'] else 1.
    eq(w,y[i,j,0])
    l,z=derivative(s,left)
    r,u=derivative(s,right) if s.crystal else (l,z)
    V=s.parent.ev(X,2)[0,4]
    target=np.array([prior,e,T,B,price])
    actual=[]
    for (g1,t1),(g2,t2) in zip(z,u):
        t=(t1+t2)*.5
        b=t[1]-s.K*(g1[:,1]@g2[:,1])
        p=s.K*((g1[:,1]-g1[:,0])**2).sum()
        actual.append(np.r_[V+t,t[1],b,p])
    diff=np.array(actual)-target
    return dict(index=[i,j],row=y[i,j],left=l,right=r if s.crystal else None,
                weightError=w-y[i,j,0],potential=V,difference=diff,
                gradPass=all(np.max(d['stencils'][1]['grad'])<1.e-5 for d in (l,r)),
                kineticPass=bool(abs(diff[1,:3]).max()<.03),
                balancePass=bool(abs(diff[1,3:]).max()<.03))

def run(n,p,t,arm,r):
    tick=time.monotonic()
    key=tag(arm,n,p,t,r)
    d=read(OUT/(key+'.json'))
    meta=dict(card=sha(OUT/(key+'.json')),script=sha(Path(__file__)))
    dest=OUT/('tail'+key+'.json')
    if dest.exists():
        assert read(dest)['meta']==meta
        return
    # Reevaluate any draw with >10% of squared influence in any monitored observable.
    indices=sorted({tuple(z['index']) for z in d['influence'].values() if z['squareShare']>.1})
    if not indices:
        return
    x,y,c=load(arm,n,p,t,r)
    s=Trial(n,p,t,arm)
    checks=[verify(s,c['cfg'],x,y,i,j) for i,j in indices]
    passed=all(z[k] for z in checks for k in ('gradPass','kineticPass','balancePass'))
    compact(dest,dict(meta=meta,checks=checks,passed=passed,seconds=time.monotonic()-tick,
                      peakKiB=resource.getrusage(0).ru_maxrss))
    print(key,len(indices),passed,max(abs(z['difference'][1]).max() for z in checks),flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('arm',choices=['carry','local'])
    ap.add_argument('reps',nargs='+',type=int)
    args=ap.parse_args()
    for r,n,p,t in product(args.reps,(64,128),'GC',(0,1)):
        run(n,p,t,args.arm,r)
