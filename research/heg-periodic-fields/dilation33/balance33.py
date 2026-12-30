# SPDX-License-Identifier: Apache-2.0
"""Diagnostic only. Restore the exact origin-marginal guide ratio on equal 0,2 paths."""
from itertools import product
from pathlib import Path
import resource
import time
import numpy as np
from scipy.optimize import brentq
from sample import load,read,sha,compact,eq,effects
from trial33 import Trial,OUT
from inspect12 import anchors
from mixture import trial,estimate,average,combine,toy,LABELS

def node(x,s):
    assert not s.crystal
    v=s.ev(x,2)
    u=v[0,5:]/np.linalg.norm(v[0,5:])
    length=1/np.linalg.norm(v[0,5:])
    def points(t):
        return x+np.asarray(t).reshape(-1,1,1)*u.reshape(1,s.n,2)
    def signed(t):
        a=s.ev(points(t))[0]
        return a[1]*v[0,1]*np.exp(a[0]-v[0,0])
    root=brentq(signed,-1.2*length,-.8*length,xtol=1.e-14)
    steps=np.array([2.**(-i) for i in range(8)])
    delta=abs(root)*np.r_[-steps[::-1],steps]
    y=points(root+delta)
    a=s.ev(y,2)
    bare=s.parent.ev(y)
    F=1+np.sum(bare[:,5:]**2,axis=1)/(3*s.n)
    T=s.kinetic(a)
    B=T-s.K*(a[:,5:]**2).sum(1)
    ratio=np.exp(a[:,0]-v[0,0])*a[:,1]*v[0,1]
    assert np.all(np.sign(ratio)==np.sign(delta))
    limit=-3*s.n*s.K
    # Check closeness to a simple node, including the small difference
    # between the normal at the observation and at the node.
    nearest=np.argsort(abs(delta))[:2]
    assert set(nearest)=={0,len(delta)-1}
    assert max(abs((B/F)[nearest]/limit-1))<.001
    return dict(root=root,estimate=length,delta=delta,amplitude=ratio,K=s.K,T=T,B=B,F=F,
                scaledT=delta*T,scaledB=B*delta**2,normalizedB=B/F,limit=limit)

def observe(n,p,t,i):
    x,y,c=load('local',n,p,t,i)
    s=Trial(n,p,t,'local')
    z,err=anchors(s,x,y,c['cfg'])
    w,e,T,B,old,U,P,br,pin,qi=y.transpose(2,0,1)
    raw,f,_=z.transpose(2,0,1)
    eq(w,raw/f if i==0 else raw)
    R=e-old-P
    d=np.stack([f,raw,e,T,B,br,R,U*R-P,np.exp(-2*U)*(R+2*P),np.exp(-2*U),old],axis=-1)
    info=dict(key=c['key'],source=sha(OUT/(c['key']+'.json')),maxError=err,F=np.quantile(f,[0,.5,.99,1]))
    if n==64 and p=='G' and t==1 and i==2:
        pos=c['influence']['B']['index']
        assert pos==[8,3918]
        info['point']=node(x[tuple(pos)][None],s)
        eq(info['point']['B'][8],B[tuple(pos)],.02)
    return d,info

def run(n,p,t):
    tick=time.monotonic()
    path=OUT/f'balance{n}{p}1{t}.json'
    code={k:sha(Path(k)) for k in ['dilation33/balance33.py','range12/mixture.py',
                                    'range12/inspect12.py','flex24/nodal.py']}
    if path.exists():
        assert read(path)['code']==code
        return read(path)
    arms,info=zip(*(observe(n,p,t,i) for i in (2,0)))
    a=trial(arms)
    mu,inf,_,_=estimate(arms,True)
    for j,(data,d) in enumerate(zip(arms,info)):
        r=data[:,:,1]
        w=r if not j else r/data[:,:,0]
        diag={}
        for k in ('E','B'):
            i=LABELS.index(k)
            prior=effects(data[:,:,i+1],w)
            post=inf[j][:,:,i]
            pair={}
            for l,z in [('ordinaryReduction',prior),('mixedReduction',post)]:
                centered=z-z.mean()
                q=centered**2
                pair[l]=dict(variance=q.mean(),maxShare=q.max()/q.sum(),maximum=abs(centered).max())
                if 'point' in d:
                    pair[l]['atNodeSample']=centered[8,3918]
            diag[k]=pair
        d['influence']=diag
    a.update(input=info,code=code,seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(path,a)
    print(path,*[a['stats'][k]['value'] for k in ('E','B')],flush=True)
    return a

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    control=toy()
    out={}
    for n in (64,128):
        z={p:average([run(n,p,t) for t in (0,1)]) for p in 'GC'}
        z['gap']={k:combine([(1,z['G'][k]),(-1,z['C'][k])]) for k in LABELS}
        out[n]=z
        print(n,z['gap']['E']['value'])
    f=OUT/'balances.json'
    if not f.exists():
        compact(f,dict(control=control,panels=out))
    else:
        for n in out:
            for p in ('G','C','gap'):
                for k in LABELS:
                    eq(out[n][p][k]['value'],read(f)['panels'][str(n)][p][k]['value'])
