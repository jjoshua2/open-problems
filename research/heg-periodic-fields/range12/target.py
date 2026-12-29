# SPDX-License-Identifier: Apache-2.0
"""Direct sampler for the single selected new window in target.md."""
import argparse
from pathlib import Path
from itertools import product
import json
import resource
import time

import numpy as np

from windowfit import pack,CUTOFF
from windows import chosen
from confirm12 import ordinary
from innerdirect import paths,measure,settings,State
from full import transform,LIM
from fits import weights
from coupled import CAP
from paths import DIR,TMP,eq,sha,read,guard,enrich,compact,quality,average
from stats31 import ratio_rows,combine
from uncertainty import _motion
from inspect12 import anchors


class Selected(State):
    def __init__(self,n,p,t):
        super().__init__(n,p,t)
        selected,h=chosen()
        # Refuse to extrapolate to a different result of a new selection.
        assert selected[p]=='s63low'
        self.basis,z,c,source=pack(n,p,63)
        self.W,self.c0=z[:1],c[0]
        self.models=self.models+[h,source]
        self.mixed,self.wm,self.cm=weights(p,n)

    def logratio(self,x):
        a=LIM*np.tanh((self.a(x)@self.v[0]-self.c)/LIM)
        b=CUTOFF*np.tanh((self.basis(x)@self.W[0]-self.c0)/CUTOFF)
        return a+b

    def fields(self,x,order):
        v=self.a(x,order,self.v)[:,0]
        u=self.basis(x,order,self.W)[:,0]
        v[:,0]-=self.c
        u[:,0]-=self.c0
        return transform(v,1.,LIM),transform(u,1.,CUTOFF)

    def compare(self,X):
        x=X.reshape(-1,self.n,2)
        rows=[]
        for i in range(0,len(x),256):
            u=self.mixed(x[i:i+256],1,self.wm[-1:])[:,0]
            u[:,0]-=self.cm[-1]
            b=transform(u,1.,CAP)
            rows.append(np.c_[b[:,0],self.K*(b[:,2:]**2).sum(1)])
        return np.concatenate(rows).reshape(*X.shape[:2],2)


def stats(y,sec):
    w,e,t,B,wide,V,P,br,pin,qi,U,Q=y.transpose(2,0,1)
    assert abs(V).max()<=CUTOFF and abs(U).max()<=CAP and min(P.min(),Q.min())>=0
    R=e-wide-P
    raw=dict(E=e,T=t,B=B,Bragg=br,price=P,priceForm=wide+P,
             weak0=R,weak1=V*R-P,reverse=np.exp(-2*V)*(R+2*P))
    obj={k:ratio_rows(v,w) for k,v in raw.items()}
    obj.update(Wide=ratio_rows(wide,w*np.exp(-2*V)),tail=ratio_rows(qi>30,pin),
               Mixed=ratio_rows(wide+Q,w*np.exp(2*(U-V))))
    forms={k:{k:1} for k in obj}
    forms.update(gain=dict(Wide=1,E=-1),gainPrice=dict(Wide=1,priceForm=-1),
                 vsMixed=dict(Mixed=1,E=-1),vsMixedPrice=dict(Mixed=1,priceForm=-1))
    return enrich(obj,forms,sec,['B','weak0','weak1','reverse'])


def run(n,p,t,smoke):
    k=f'target{n}{p}1{t}'
    s=Selected(n,p,t)
    c=settings(s,n,p,t,0,True,smoke)
    seed=c['seed']+12000000
    c.update(seed=seed,shift=seed+200000 if p=='C' else None,
             window=sha(Path(__file__)),variant='s63low')
    file=DIR/(k+'.json')
    bank=TMP/(k+'.npz')
    if not smoke and file.exists():
        j=read(file)
        assert j['cfg']==c and j['bank']==sha(bank)
        return j
    start=time.monotonic()
    X,info=paths(s,c)
    gen=time.monotonic()-start
    y,prior=measure(s,c,X)
    y=np.concatenate([y,s.compare(X)],axis=2)
    secs=time.monotonic()-start
    j=stats(y,secs)
    for name,d in prior['stats'].items():
        eq(j['stats']['weak0' if name=='check' else name]['value'],d['value'])
    if smoke:
        z,err=anchors(s,X,y[:,:,:10],c)
        return dict(cfg=c,ordinary=ordinary(s,X[:1,-1]),anchor=err,info=info,
                    maxPointError=prior['maxPointError'],seconds=secs)
    motion=_motion(X,k)
    peak=resource.getrusage(0).ru_maxrss
    tmp=bank.with_suffix('.partial')
    with tmp.open('wb') as f:
        np.savez(f,x=X,rows=y,meta=json.dumps(c))
    tmp.replace(bank)
    d=dict(**j,key=k,cfg=c,bank=sha(bank),info=info,motion=motion,
           seconds=time.monotonic()-start,sampleSeconds=gen,peakKiB=max(peak,resource.getrusage(0).ru_maxrss),
           point=prior['maxPointError'])
    print(k,d['seconds'],*(j['stats'][key]['value'] for key in ('E','vsMixed','vsMixedPrice','B')),d['flags'],
          flush=True)
    compact(file,d)
    return d


def study(n,smoke):
    guard([0,1])
    jobs={(p,t):run(n,p,t,smoke) for p,t in product('GC',[0,1])}
    if smoke:
        compact(DIR/f'target{n}smoke.json',list(jobs.values()))
        return
    panels={}
    for label,tt in [('10',[0]),('11',[1]),('all',[0,1])]:
        G,C=[average([jobs[p,t] for t in tt]) for p in 'GC']
        panels[label]=dict(G=G,C=C,gap={k:combine([(1,G[k]),(-1,C[k])]) for k in G})
    print(n,'gap',panels['all']['gap']['E']['value'],flush=True)
    compact(DIR/f'target{n}pool.json',dict(panels=panels,diagnostics=quality(jobs,'E'),
             seconds=sum(u['seconds'] for u in jobs.values()),peakKiB=max(u['peakKiB'] for u in jobs.values())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('n',type=int,choices=[64,128])
    ap.add_argument('--run',action='store_true')
    args=ap.parse_args()
    study(args.n,not args.run)
