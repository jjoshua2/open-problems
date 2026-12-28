# SPDX-License-Identifier: Apache-2.0
"""Direct follow-up with the fitted two-scale correlations. See fresh.md."""
import argparse
import json
from pathlib import Path
import resource
import time
from itertools import product

import numpy as np

from coupled import CAP
from fits import weights
from full import LIM,transform
from innerdirect import State,settings,paths,measure
from paths import DIR,TMP,guard,eq,sha,compact,read,enrich,quality,average
from stats31 import ratio_rows,combine
from uncertainty import _motion


class Wave(State):
    def __init__(self,n,p,t,variant):
        super().__init__(n,p,t)
        self.basis,W,h=weights(p,n)
        self.models=self.models+[sha(DIR/f'fit{p}.json')]
        self.variant=variant
        if variant=='mixed':
            self.W,self.h,self.cmix=W[-1:],h[-1:],np.ones(1)
        else:
            assert variant=='ritz'
            self.W,self.h=W,h
            model=DIR/'ritzFit.json'
            from ritz import bounds
            chosen=read(model)
            assert chosen['script']==sha(Path('range12/ritz.py'))
            for z in chosen['jobs'][p]['rows']:
                assert z['source']==sha(DIR/('contrast'+z['key']+'.json'))
            self.cmix=np.array(chosen['jobs'][p]['full']['c'])
            assert bounds(self.cmix)[0]>.25-1.e-10
            self.models.append(sha(model))

    def logratio(self,x):
        a=LIM*np.tanh((self.a(x)@self.v[0]-self.c)/LIM)
        z=CAP*np.tanh((self.basis(x)@self.W.T-self.h)/CAP)
        return a+np.log1p(np.expm1(z)@self.cmix)

    def fields(self,x,order):
        v=self.a(x,order,self.v)[:,0]
        v[:,0]-=self.c
        a=transform(v,1.,LIM)
        r=self.basis(x,order,self.W)
        r[:,:,0]-=self.h
        j=transform(r.reshape(-1,r.shape[-1]),1.,CAP).reshape(r.shape)
        R=1+np.expm1(j[:,:,0])@self.cmix
        assert R.min()>.25-1.e-9
        alpha=np.exp(j[:,:,0])*self.cmix/R[:,None]
        b=np.einsum('bi,bij->bj',alpha,j)
        b[:,0]=np.log(R)
        b[:,1]+=np.einsum('bi,bij,bij->b',alpha,j[:,:,2:],j[:,:,2:])-(b[:,2:]**2).sum(1)
        return a,b

    def short(self,X):
        col=[]
        z=X.reshape(-1,self.n,2)
        for i in range(0,len(z),256):
            v=self.b2.first(z[i:i+256],self.w[0])
            v[:,0]-=self.d
            b=transform(v,1.,CAP)
            col.append(np.c_[b[:,0],self.K*(b[:,2:]**2).sum(1)])
        return np.concatenate(col).reshape(*X.shape[:2],2)


def name(n,p,t,i,variant):
    return f'{variant}{n}{p}r{i}1{t}'


def setup(s,n,p,t,i,smoke):
    c=settings(s,n,p,t,i,True,smoke)
    seed=c['seed']+(5000000 if s.variant=='mixed' else 7000000)
    c.update(seed=seed,shift=seed+200000 if p=='C' else None,
             variant=s.variant,fresh=sha(Path(__file__)))
    return c


def diagnostics(y,secs):
    w,e,T,B,wide,V,P,br,pin,qi,U,pu=y.transpose(2,0,1)
    r=e-wide-P
    assert np.isfinite(y).all() and np.min([P,pu])>=0 and abs(U).max()<=CAP
    obj={k:ratio_rows(z,w) for k,z in dict(E=e,T=T,B=B,Bragg=br,priceForm=wide+P,price=P,
        weak0=r,weak1=V*r-P,reverse=np.exp(-2*V)*(r+2*P)).items()}
    obj.update(tail=ratio_rows(qi>30,pin),Wide=ratio_rows(wide,w*np.exp(-2*V)),
               Inner=ratio_rows(wide+pu,w*np.exp(2*(U-V))))
    forms={k:{k:1} for k in obj}
    forms.update(gain=dict(Wide=1,E=-1),gainPrice=dict(Wide=1,priceForm=-1),
        vsShort=dict(Inner=1,E=-1),vsShortPrice=dict(Inner=1,priceForm=-1))
    return enrich(obj,forms,secs,['weak0','weak1','reverse','B'])


def ordinary(s,x):
    v=s.ev(x,2)
    eq(v[:,0],s.parent.ev(x)[:,0]+s.logratio(x))
    _,b=s.fields(x,2)
    a1,b1=s.fields(x,1)
    eq(b1[:,2:],b[:,2:])
    eq(b[:,2:].reshape(-1,s.n,2).sum(1),0.)
    d=np.eye(2*s.n).reshape(-1,s.n,2)
    st=[]
    for h in (.001,.0005):
        y=x+np.vstack([k*h*d for k in (-2,-1,1,2)])
        q=np.vstack([s.parent.ev(points) for points in np.array_split(y,8)])
        l,m,p,t=(q[:,1]*v[0,1]*np.exp(q[:,0]+s.logratio(y)-v[0,0])).reshape(4,-1)
        T=-s.K*(-l+16*m-30+16*p-t).sum()/(12*h*h)
        err=abs(T-s.kinetic(v)[0])
        g=(l-8*m+8*p-t)/(12*h)
        grad=np.max(abs(g-v[0,5:])/(1+abs(g)))
        assert grad<4.e-6 and err<.02,(h,grad,err)
        st.append(dict(h=h,grad=grad,kinetic=err))
    return st


def run(n,p,t,i,variant,smoke):
    key=name(n,p,t,i,variant)
    file=DIR/(key+'.json')
    bank=TMP/(key+'.npz')
    s=Wave(n,p,t,variant)
    c=setup(s,n,p,t,i,smoke)
    if file.exists() and not smoke:
        j=read(file)
        assert j['cfg']==c and sha(bank)==j['bank']
        return j
    tick=time.monotonic()
    X,info=paths(s,c)
    sample=time.monotonic()-tick
    y,old=measure(s,c,X)
    y=np.concatenate((y,s.short(X)),axis=-1)
    cost=time.monotonic()-tick
    motion=_motion(X,key)
    if smoke:
        return dict(cfg=c,stencil=ordinary(s,X[:1,-1]),seconds=cost,info=info,point=old['maxPointError'])
    stats=diagnostics(y,cost)
    for f,d in old['stats'].items():
        eq(stats['stats'][f if f!='check' else 'weak0']['value'],d['value'])
    tmp=bank.with_suffix('.partial')
    with tmp.open('wb') as f:
        np.savez(f,x=X,rows=y,meta=json.dumps(c))
    tmp.replace(bank)
    out=dict(key=key,bank=sha(bank),cfg=c,motion=motion,info=info,point=old['maxPointError'],
             seconds=time.monotonic()-tick,sampleSeconds=sample,peakKiB=resource.getrusage(0).ru_maxrss,**stats)
    compact(file,out)
    print(key,out['seconds'],*(stats['stats'][k]['value'] for k in ('E','vsShort','vsShortPrice','B')),
          out['flags'],flush=True)
    return out


def summarize(n,variant,reps):
    assert len(reps)==len(set(reps)) and all(0<=i<=9 for i in reps)
    guard([0,1])
    jobs={}
    ids=[]
    for i,p,t in product(reps,'GC',[0,1]):
        k=name(n,p,t,i,variant)
        d=read(DIR/(k+'.json'))
        c=d['cfg']
        assert c==setup(Wave(n,p,t,variant),n,p,t,i,False)
        assert d['bank']==sha(TMP/(k+'.npz'))
        ids.extend(d['motion']['chainIDs']+[c['seed']]+([c['shift']] if p=='C' else []))
        jobs[i,p,t]=d
    assert len(set(ids))==len(ids)
    from ledger import tally
    old=set()
    tally([0,1],old)
    assert not old.intersection(ids)
    for ext in DIR.glob(f'{variant}*r?1?.json'):
        j=read(ext)
        if j['cfg']['n']==n and j['cfg']['rep'] in reps:
            continue
        assert not set(ids).intersection(j['motion']['chainIDs']+[j['cfg']['seed'],j['cfg']['shift']])
    panels={}
    both=[0,1]
    for tag,ii,tt in [('all',reps,both),('10',reps,[0]),('11',reps,[1])]+[
                        (f'rep{i}',[i],both) for i in reps]:
        G,C=[average([jobs[i,p,t] for i,t in product(ii,tt)]) for p in 'GC']
        panels[tag]=dict(G=G,C=C,gap={k:combine([(1,G[k]),(-1,C[k])]) for k in G})
    print(n,'gap',panels['all']['gap']['E']['value'],flush=True)
    compact(DIR/(variant+str(n)+'pool'+''.join(map(str,reps))+'.json'),
            dict(panels=panels,quality=quality(jobs,'E'),seconds=sum(j['seconds'] for j in jobs.values()),
                 peakKiB=max(j['peakKiB'] for j in jobs.values()),ids=ids))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('op',choices=['run','smoke','pool'])
    ap.add_argument('variant',choices=['mixed','ritz'])
    ap.add_argument('n',type=int,choices=[64,128])
    ap.add_argument('reps',type=int,nargs='+')
    a=ap.parse_args()
    if a.op=='pool':
        summarize(a.n,a.variant,a.reps)
    else:
        smoke=a.op=='smoke'
        rows=[run(a.n,p,t,i,a.variant,smoke) for i,p,t in product(a.reps,'GC',[0,1])]
        if smoke:
            compact(DIR/f'{a.variant}{a.n}smoke.json',rows)
