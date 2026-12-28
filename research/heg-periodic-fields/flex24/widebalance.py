# SPDX-License-Identifier: Apache-2.0
"""Two physical samplers and one parent-gradient guide on the fitted fluid."""
import resource
import time
import numpy as np

from onpath import bank
from stats31 import ratio_rows, summarize, combine
from train import OUTPUT, compact
from uncertainty import _autocov, _blocks

D=2/3
NAMES=('F','E','T','B','p30','p120','priceCheck')
CLOSE=dict(rtol=5.e-11,atol=1.e-8)


def estimate(arms,detail=False,mass=None):
    if mass is None:
        mass=[np.full(len(v),1/(3*len(v))) for v in arms]
    y=np.concatenate(arms)
    w=np.concatenate(mass)[:,None]/y.shape[1]
    a=np.ascontiguousarray(y[:,:,0])
    if a.min()<1:
        raise ValueError('Bad density ratio')
    # Safeguarded Newton steps in log normalizer. Keep D fixed in deletions.
    lo,hi=0.,np.log(a.max())+1.e-10
    z=np.log(1/np.sum(w/a))
    for j in range(64):
        u=1/(1+(.5/np.exp(z))*a)
        r=(w*u).sum()-D
        slope=(w*u*(1-u)).sum()
        if abs(r)<2.e-14:
            break
        if r>0:
            hi=z
        else:
            lo=z
        znew=z-r/slope
        z=znew if lo<znew<hi else (lo+hi)/2
    else:
        raise ArithmeticError('Bridge root')
    p=w*u/D
    mu=np.einsum('ij,ijk->k',p,y)
    np.testing.assert_allclose(mu[0],np.exp(z),**CLOSE)
    if not detail:
        return mu
    v=y-mu
    adj=np.einsum('ij,ijk->k',p*(1-u),v)
    inf=(u/D)[:,:,None]*v-((u-D)/slope)[:,:,None]*adj
    return mu,np.split(inf,np.cumsum(list(map(len,arms)))[:-1]),slope/(D*(1-D))


def jack(v):
    parts=[]
    for i,a in enumerate(v):
        leave=[]
        for k in range(len(a)):
            arms=v.copy()
            arms[i]=np.delete(a,k,axis=0)
            leave.append(estimate(arms))
        parts.append((leave-np.mean(leave,axis=0))*np.sqrt(1-1/len(a)))
    return np.concatenate(parts)


def triple(v):
    m,t=v[0].shape[:2]
    mu,inf,overlap=estimate(v,True)
    p=jack(v)
    starts=[[a[j::2] for a in v] for j in (0,1)]
    times=[[a[:,j*t//2:(j+1)*t//2] for a in v] for j in (0,1)]
    se_s=np.linalg.norm(np.concatenate([jack(a) for a in starts]),axis=0)
    se_t=np.linalg.norm(jack(times[0])-jack(times[1]),axis=0)
    ds=estimate(starts[0])-estimate(starts[1])
    dt=estimate(times[0])-estimate(times[1])
    lags=[_autocov(a)[1] for a in inf]
    lagse=np.linalg.norm([a['lagSE'] for a in lags],axis=0)/3
    blocks={str(b):np.sqrt(sum(_blocks(a,b) for a in inf)/(m*t))/3 for b in (8,32,128,512,1024,2048)}
    out={k:dict(value=[mu[i],np.linalg.norm(p[:,i])],start=[ds[i],se_s[i]],time=[dt[i],se_t[i]],
        lagSE=lagse[i],blocks={b:s[i] for b,s in blocks.items()}) for i,k in enumerate(NAMES)}
    return dict(stats=out,overlap=overlap,lag=lags,cov=p.T@p)


def inputs(rs,i,t):
    _,y,id=bank(rs,'G',i,t)
    w,e,T,B=y[:,:,:4].transpose(2,0,1)
    F=1+y[:,:,14]/3
    q=y[:,:,15]
    np.testing.assert_allclose(B,T-q*5.e5/(rs*rs),**CLOSE)
    guide=(i%3==1)
    np.testing.assert_allclose(w,1/F if guide else 1.,**CLOSE)
    v=np.stack([F,e,T,B,q>30,q>120,e-y[:,:,6]],axis=-1)
    # Same tilted law p/(1+F) for each sampler. Diagnostic only.
    a=summarize({name:ratio_rows(v[:,:,i],w/(1+F)) for i,name in enumerate(NAMES[1:],1)})
    source=dict(**id,qMax=q.max(),counts=[int((q>u).sum()) for u in (30,120)],
                tilt=a['stats'],minTiltESS=min(s['ESS'] for s in a['weights'].values()))
    return v,source


def pool(rows):
    def avg(key):
        return combine([(1/len(rows),r['stats'][key]) for r in rows])
    total={k:avg(k) for k in NAMES}
    checks={}
    for name,i,j in [('direct-guide',0,1),('mala-guide',2,1),('mala-direct',2,0)]:
        checks[name]={k:combine([(a/len(rows),r['sources'][m]['tilt'][k])
                      for r in rows for a,m in ((1,i),(-1,j))]) for k in NAMES[1:]}
    return dict(physical=total,tiltDifferences=checks)


def run(rs):
    jobs=[]
    for i in (0,3):
        for t in (0,1):
            values,src=zip(*(inputs(rs,i+k,t) for k in range(3)))
            job=dict(**triple(list(values)),sources=src)
            jobs.append(job)
            print(rs,i,t,job['overlap'],job['stats']['B']['value'],flush=True)
    return dict(jobs=jobs,both=pool(jobs),tw10=pool(jobs[::2]),tw11=pool(jobs[1::2]),
                first=pool(jobs[:2]),second=pool(jobs[2:]))


def tests():
    # F=1,3 with equal probability and guide masses .25,.75
    arms=[np.array([[1.,2.],[1.,2.],[3.,8.],[3.,8.]])[:,None,:] for _ in range(3)]
    arms[1][1]=arms[1][2]
    val,inf,overlap=estimate(arms,True)
    np.testing.assert_allclose(val,[2.,5.],**CLOSE)
    w=np.ones((3,4))/12
    shift=np.zeros_like(w)
    shift[1,0]=1
    shift[1,1]=-1
    h=1.e-5
    deriv=(estimate(arms,mass=w+h*shift)-estimate(arms,mass=w-h*shift))/(2*h)
    np.testing.assert_allclose(deriv,inf[1][0,0]-inf[1][1,0],**CLOSE)
    return dict(value=val,derivative=deriv,overlap=overlap)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    start=time.monotonic()
    obj=dict(test=tests(),data={rs:run(rs) for rs in [31,32]})
    compact(OUTPUT/'widebalance.json',dict(**obj,seconds=time.monotonic()-start,
            peakKiB=resource.getrusage(0).ru_maxrss))
