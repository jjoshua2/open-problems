# SPDX-License-Identifier: Apache-2.0
"""Signed finite differences at maximum absolute statistical influence, per phase."""
from pathlib import Path
from itertools import product
import time
import resource
import argparse
import numpy as np

from bounded import MASS
from bridge import shifts,log_gaussian
from umbrella import q
from innerdirect import State
from confirm12 import Wave,name
from inspect12 import anchors
from paths import DIR,TMP,WORK,read,identity,eq,sha,compact,guard,enrich
from stats31 import ratio_rows,combine


def locate(variant,n,p,reps):
    tests=[]
    for i,g,t in product(reps,[0,1] if variant=='inner' else [1],[0,1]):
        if variant=='inner':
            k,d,h=identity((n,i,g,p,t))
            path=WORK/(k+'.npz')
            assert read(DIR/('audit'+k+'.json'))['bank']==sha(path)
        else:
            k=name(n,p,t,i,variant)
            file=DIR/(k+'.json')
            d=read(file)
            h=sha(file)
            path=TMP/(k+'.npz')
            assert d['bank']==sha(path)
        loc=d['stats']['E']['influenceQuantiles'][-1]
        tests.append((loc,k,path,d,h))
    return max(tests,key=lambda u:u[0])


def test(variant,n,p,reps):
    tick=time.monotonic()
    loc,k,path,d,fingerprint=locate(variant,n,p,reps)
    c=d['cfg']
    t=c['tw']
    s=State(n,p,t) if variant=='inner' else Wave(n,p,t,variant)
    assert c['models']==s.models
    with np.load(path,allow_pickle=False) as arch:
        X=arch['x']
        y=arch['rows']
    w,e,T=y[:,:,:3].transpose(2,0,1)
    E=np.average(e,weights=w)
    influence=w*(e-E)/w.mean()
    i,j=map(int,np.unravel_index(np.argmax(abs(influence)),w.shape))
    eq(abs(influence[i,j]),loc)
    W=w[i,j]
    x=X[i,j:j+1]
    idx=np.arange(len(X))!=i
    row=i*w.shape[1]+j
    if p=='C':
        a,h=shifts(s.parent,w.size,c['shift'])
        half=h[row:row+1,None,:]/2
        mid=x-a[row]*half
        points=np.vstack([mid,mid-half,mid+half])
        probs=np.r_[np.log(MASS)+log_gaussian(s.parent,h[row:row+1]),np.log([(1-MASS)/2]*2)]
    else:
        points=np.repeat(x,3,axis=0)
        probs=np.log([.5,.25,.25])
    actual=s.ev(points,1)
    signs=actual[:,1]
    logs=actual[:,0]
    F=1+q(s.parent.ev(points,1))/(3*n) if c['guide'] else np.ones(3)
    den=np.logaddexp.reduce(2*logs+np.log(F)+probs)
    raw=signs[1]*signs[2]*np.exp(logs[1]+logs[2]-den)
    eq(raw,W)
    eq(raw*s.kinetic(actual[1:]).mean(),W*T[i,j],2.e-5)
    def stencil(step):
        vals=[]
        changes=[]
        for side in ([1,2] if p=='C' else [1]):
            delta=step*np.eye(2*n).reshape(-1,n,2)
            z=points[side]+np.vstack([d*delta for d in (-2,-1,1,2)])
            u=np.vstack([s.parent.ev(batch) for batch in np.array_split(z,8)])
            overlap=u[:,1]*signs[3-side]*np.exp(u[:,0]+s.logratio(z)+logs[3-side]-den)
            l,m,r,v=overlap.reshape(4,-1)
            vals.append(-s.K*(-l+16*m-30*raw+16*r-v).sum()/(12*step**2))
            changes.append(int((u[:,1]!=signs[side]).sum()))
        err=np.mean(vals)-W*T[i,j]
        return dict(h=step,T=np.mean(vals),delta=err,impact=err/w.sum(),flips=changes)
    tests=[stencil(h) for h in (.001,.0005)]
    assert max(abs(z['impact']) for z in tests)<1.e-5,tests
    print(k,loc,W,tests,flush=True)
    return dict(source=fingerprint,key=k,chain=i,observation=j,weight=W,local=e[i,j],kinetic=T[i,j],
           contribution=W*T[i,j],influence=influence[i,j],withoutRow=(E-e[i,j])*W/(w.sum()-W),
           withoutChain=np.average(e[idx],weights=w[idx])-E,tests=tests,seconds=time.monotonic()-tick)


def condition(n,variant,reps):
    res={}
    for i,p,t in product(reps,'GC',[0,1]):
        k=name(n,p,t,i,variant)
        tick=time.monotonic()
        d=read(DIR/(k+'.json'))
        wave=Wave(n,p,t,variant)
        bank=TMP/(k+'.npz')
        assert sha(bank)==d['bank']
        with np.load(bank,allow_pickle=False) as arch:
            y=arch['rows'][:,:,:10]
            a,err=anchors(wave,arch['x'],y,d['cfg'])
        w,e,T,B,old,U,P,br,pin,qi=y.transpose(2,0,1)
        alt=a[:,:,0]*pin
        obj=dict(E=ratio_rows(e,w),B=ratio_rows(B,w),anchor=ratio_rows(e,alt),anchorB=ratio_rows(B,alt))
        forms=dict(anchorDiff=dict(anchor=1,E=-1),anchorDiffB=dict(anchorB=1,B=-1))
        z=enrich(obj,forms,d['seconds'],forms)
        res[k]=dict(**z,err=err,seconds=time.monotonic()-tick,source=sha(DIR/(k+'.json')))
        print(k,err,z['stats']['anchorDiff']['value'],flush=True)
    return res


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('variant',choices=['inner','mixed','ritz'])
    ap.add_argument('n',type=int,choices=[64,128])
    ap.add_argument('reps',type=int,nargs='+')
    a=ap.parse_args()
    assert len(a.reps)==len(set(a.reps))
    guard([0,1])
    start=time.monotonic()
    result={p:test(a.variant,a.n,p,a.reps) for p in 'GC'}
    cond=condition(a.n,a.variant,a.reps) if a.variant!='inner' else {}
    compact(DIR/(f'points{a.variant}{a.n}_'+''.join(map(str,a.reps))+'.json'),
           dict(results=result,condition=cond,script=sha(Path(__file__)),
                seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss))
