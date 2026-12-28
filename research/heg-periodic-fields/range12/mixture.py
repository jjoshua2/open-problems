# SPDX-License-Identifier: Apache-2.0
"""Eliminate the translation anchor before bridging the direct and guided laws."""
import argparse
import time
import resource
import numpy as np

from paths import key,identity,DIR,WORK,TMP,read,sha,eq,compact,average,combine
from nodal import root
from paths import guard
from pathlib import Path
from uncertainty import _autocov,_blocks

LABELS=('Z','E','T','B','Bragg','weak0','weak1','reverse','gain','gainPrice')


def observable(n,i,g,p,t):
    k,d,h=identity((n,i,g,p,t))
    chk=read(DIR/f'audit{k}.json')
    path=TMP/f'audit{k}.npy'
    assert h==chk['source'] and sha(path)==chk['cache']
    assert chk['script']==sha(Path('range12/inspect12.py')) and chk['bank']==sha(WORK/(k+'.npz'))
    raw,f,_=np.load(path,allow_pickle=False).transpose(2,0,1)
    with np.load(WORK/(k+'.npz'),allow_pickle=False) as bank:
        w,e,T,B,old,U,P,br,pin,qi=bank['rows'].transpose(2,0,1)
    eq(raw/f if g else raw,w)
    R=e-old-P
    return np.stack([f,raw,e,T,B,br,R,U*R-P,np.exp(-2*U)*(R+2*P),np.exp(-2*U),old],axis=-1)


def estimate(arms,full=False,mass=None):
    if mass is None:
        mass=[np.full(len(y),.5/len(y)) for y in arms]
    a=np.concatenate(arms)
    w=np.concatenate(mass)[:,None]/a.shape[1]
    F,r=a[:,:,0],a[:,:,1]
    z,u,h=root(F,w)
    D=w*u
    eq((2*D*F).sum(),np.exp(z))
    # Trial, with signed weight r, and Wide with the extra exp(-2U).
    den=np.sum(D*r)
    wide=r*a[:,:,9]
    dw=np.sum(D*wide)
    assert min(den,dw)>0
    physical=np.einsum('mt,mtk->k',D*r/den,a[:,:,2:9])
    old=np.sum(D*wide*a[:,:,10])/dw
    mu=np.r_[np.exp(z),physical,old-physical[0],old-physical[0]+physical[4]]
    if not full:
        return mu
    # Influence at fixed logZ, followed by the derivative of its root.
    body=(u*r/den)[:,:,None]*(a[:,:,2:9]-physical)
    g=u*wide/dw*(a[:,:,10]-old)-body[:,:,0]
    I=np.concatenate([np.zeros_like(u[:,:,None]),body,g[:,:,None],(g+body[:,:,4])[:,:,None]],axis=2)
    b=np.einsum('mt,mtk->k',w*(1-u),I)
    b[0]=np.exp(z)
    I-=((u-.5)/h)[:,:,None]*b
    assert np.isfinite(I).all()
    return mu,np.split(I,[len(arms[0])]),float(4*h),float(2*den)


def jack(arms):
    diffs=[]
    for i,y in enumerate(arms):
        deletions=[]
        for j in range(len(y)):
            sub=list(arms)
            sub[i]=np.delete(y,j,axis=0)
            deletions.append(estimate(sub))
        diffs.append((deletions-np.mean(deletions,axis=0))*np.sqrt(1-1/len(y)))
    return np.concatenate(diffs)


def trial(v):
    m,t=v[0].shape[:2]
    mu,inf,overlap,den=estimate(v,True)
    u=jack(v)
    ds,dt=([a[0::2] for a in v],[a[1::2] for a in v]),([a[:,:t//2] for a in v],[a[:,t//2:] for a in v])
    start,timepart=[(estimate(a)-estimate(b)) for a,b in (ds,dt)]
    startse=np.linalg.norm(np.concatenate([jack(a) for a in ds]),axis=0)
    timese=np.linalg.norm(jack(dt[0])-jack(dt[1]),axis=0)
    lags=[_autocov(a)[1] for a in inf]
    lse=.5*np.linalg.norm([a['lagSE'] for a in lags],axis=0)
    blocks={str(b):.5*np.sqrt(sum(_blocks(a,b) for a in inf)/(m*t)) for b in (8,32,128,512,1024,2048)}
    err=np.linalg.norm(u,axis=0)
    stats={k:dict(value=[mu[j],err[j]],blocks={b:x[j] for b,x in blocks.items()},
                  lagSE=lse[j],start=[start[j],startse[j]],time=[timepart[j],timese[j]])
           for j,k in enumerate(LABELS)}
    return dict(stats=stats,cov=u.T@u,overlap=overlap,normalization=den,lag=lags)


def toy():
    # Under p, both sites are equally likely. Under g, masses are .25 and .75.
    # The second site has negative relative sign. Each law has full support.
    sites=np.array([[1.,1.,4.,3.,2.,.1,.3,.4,.5,.9,8.],
                    [3.,-.4,6.,5.,1.,.2,.2,.7,.1,1.4,6.]])
    arms=[sites[[0,0,1,1],None],sites[[0,1,1,1],None]]
    mu,inf,h,den=estimate(arms,True)
    eq(mu[0],2.)
    eq(mu[1],(4-.4*6)/.6)
    eq(mu[-2],(.9*8-.56*6)/(.9-.56)-mu[1])
    w=np.ones((2,4))/8
    diff=np.zeros_like(w)
    diff[1,0]=1.
    diff[1,1]=-1.
    step=1.e-6
    derivative=(estimate(arms,mass=w+step*diff)-estimate(arms,mass=w-step*diff))/(2*step)
    eq(derivative,inf[1][0,0]-inf[1][1,0])
    return dict(estimate=mu,derivative=derivative,overlap=h,den=den)


def study(n,reps):
    jobs={}
    for i in reps:
        for t in [0,1]:
            for p in 'GC':
                job=trial([observable(n,i,g,p,t) for g in [0,1]])
                print(n,p,i,t,job['stats']['E']['value'],job['stats']['B']['value'],flush=True)
                jobs[p,i,t]=job
    out={}
    for label,ii,tt in [('all',reps,[0,1]),('10',reps,[0]),('11',reps,[1])]+[
                        ('rep'+str(i),[i],[0,1]) for i in reps]:
        G,C=[average([jobs[p,i,t] for i in ii for t in tt]) for p in 'GC']
        out[label]=dict(G=G,C=C,gap={k:combine([(1,G[k]),(-1,C[k])]) for k in LABELS})
    out['jobs']={f'{p}{i}1{t}':v for (p,i,t),v in jobs.items()}
    return out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('rep',type=int,nargs='+')
    args=ap.parse_args()
    guard(args.rep)
    tick=time.monotonic()
    test=toy()
    data={n:study(n,args.rep) for n in [64,128]}
    compact(DIR/('mixture'+''.join(map(str,args.rep))+'.json'),
            dict(test=test,data=data,seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))
