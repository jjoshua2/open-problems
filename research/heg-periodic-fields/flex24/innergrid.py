# SPDX-License-Identifier: Apache-2.0
"""Both gradients from scratch on R0 and R1 in an independent parent law."""
import argparse
import json
from pathlib import Path
import time
import resource
import numpy as np

from angular import A2,background,CAP
from carry import inputs,key
from full import LIM
from innerfit import S
from innerscore import parms
from stats31 import ratio_rows,summarize,combine
from train import OUTPUT,compact,sha
from wide import Wide,models

RS=32


def read(p):
    return json.loads(p.read_bytes())


class Scaled(Wide):
    """Evaluate the second length via the C++ length parameter in original coordinates."""
    def __init__(self,n):
        super().__init__(n)
        self.bg=background(n)*S**2

    def first(self,x,v):
        x=np.ascontiguousarray(x,dtype=np.float64)
        assert x.ndim==3 and x.shape[1:]==(self.n,2) and x.size and np.isfinite(x).all()
        v=np.ascontiguousarray(v,dtype=np.float64)
        assert v.shape==(len(self.labels),) and np.isfinite(v).all()
        z=np.empty((len(x),2*self.n+2))
        ptr=lambda a:a.ctypes.data
        self.fn(len(x),self.n,len(v),ptr(self.factors),1,ptr(v),ptr(x),ptr(self.cell),
                ptr(self.inv),A2*S*S,ptr(self.bg),ptr(z),1)
        assert np.isfinite(z).all()
        return z


def features(p,n):
    a,v,c,_,_=models(p,n)
    fit,h=parms(p)
    return (a,v[-1:],c[-1]),(Scaled(n),np.asarray(fit['fit']['w']),fit['fit']['offset']*n/128),fit['scalar']['delta'],h


def evaluate(x,terms):
    (a,v,c),(b,u,d),alpha,_=terms
    n=a.n
    K=5.e5/(n*RS**2)
    def squash(z,c,cap):
        y=np.tanh((z[:,0]-c)/cap)
        return cap*y,(1-y*y)[:,None]*z[:,2:]
    def norm(g):
        return K*np.einsum('ij,ij->i',g,g)
    out=[]
    raw=x.reshape(-1,n,2)
    for j in range(0,len(raw),512):
        part=raw[j:j+512]
        A,g=squash(a(part,1,v)[:,0],c,LIM)
        B,h=squash(b.first(part,u),d,CAP)
        P,Q,R=norm(g),norm(h),norm(g+h)
        cross=2*K*(g*h).sum(1)
        np.testing.assert_allclose(P+Q+cross,R,rtol=5.e-12,atol=1.e-10)
        out.append(np.stack([A,B,P,Q,R,cross],axis=1))
    return np.concatenate(out).reshape(12,8192,6).transpose(2,0,1)


def fingerprint(p,src):
    return {k:sha(path) for k,path in {'program':Path(__file__),
        'previous':OUTPUT/('u'+src+'.json'),'fit':OUTPUT/f'inner{p}.json',
        'base':OUTPUT/f'wide{p}.json'}.items()}


def score(p,n,i,t):
    src=key(p,n,RS,i,t)
    path=OUTPUT/('igrid_'+src+'.json')
    stamp=fingerprint(p,src)
    if path.exists():
        assert read(path)['stamp']==stamp
        return
    start=time.monotonic()
    terms=features(p,n)
    assert terms[-1]==stamp['fit']
    x,_,y,_,source=inputs(p,n,RS,i,t)
    old=read(OUTPUT/('u'+src+'.json'))
    assert old['source']==source
    A,B,P,Q,R,cross=evaluate(x,terms)
    w,e=y[:,:,:2].transpose(2,0,1)
    z=1+terms[2]
    v=w*np.exp(2*(A+B))
    obj=dict(Refit=ratio_rows(e,w),Wide=ratio_rows(e+P,w*np.exp(2*A)),
             Inner=ratio_rows(e+R,v),Scale=ratio_rows(e+z*z*P,w*np.exp(2*z*A)),
             cross=ratio_rows(cross,v),newPrice=ratio_rows(Q,v),
             fullPrice=ratio_rows(R,v),oldB=ratio_rows(y[:,:,3],w))
    forms={k:{k:1} for k in obj}
    forms.update(gain={'Wide':1,'Inner':-1},rescale={'Wide':1,'Scale':-1},
                 extra={'Scale':1,'Inner':-1},total={'Refit':1,'Inner':-1})
    d=summarize(obj,forms)
    elapsed=time.monotonic()-start
    for oldkey,new in [('E','Refit'),('wide','Wide')]:
        np.testing.assert_allclose(d['stats'][new]['value'],old['measure']['stats'][oldkey]['value'],
                                   atol=2.e-7,rtol=0.)
    flags=[]
    for k,r in d['stats'].items():
        r['maxBlockSE']=max(r['blocks'].values())
        r['ESSperSecond']=w.size/(elapsed*max(1.,r['tau']))
        for field in ('time','start'):
            if abs(r[field][0])>max(3*r[field][1],1.e-8):
                flags.append([k,field,r[field]])
        if r['lagLimit']:
            flags.append([k,'lagLimit'])
    for k in ('Wide','Scale','Inner'):
        r=d['weights'][k]
        if r['ESS']<.25 or r['maxRelative']>100 or r['sign']<.2:
            flags.append([k,'weight',r])
    compact(path,dict(stamp=stamp,flags=flags,seconds=elapsed,peakKiB=resource.getrusage(0).ru_maxrss,
                      logRange=[(A+B).min(),(A+B).max()],**d))
    print(src,elapsed,d['stats']['gain']['value'],d['stats']['cross']['value'],flush=True)


def pool(n):
    jobs={}
    flags={}
    seen=set()
    for p in 'GC':
        for i in (0,1):
            for t in (0,1):
                src=key(p,n,RS,i,t)
                d=read(OUTPUT/('igrid_'+src+'.json'))
                assert d['stamp']==fingerprint(p,src)
                ids=read(OUTPUT/('u'+src+'.json'))['source']['ids']
                assert len(set(ids))==12 and seen.isdisjoint(ids)
                seen.update(ids)
                jobs[p,i,t]=d
                if d['flags']:
                    flags[src]=d['flags']
    out={}
    for name,ii,tt in [('both',[0,1],[0,1]),('10',[0,1],[0]),('11',[0,1],[1]),
                       ('R0',[0],[0,1]),('R1',[1],[0,1])]:
        a={}
        for p in 'GC':
            rows=[jobs[p,i,t] for i in ii for t in tt]
            a[p]={k:combine([(1/len(rows),j['stats'][k]) for j in rows]) for k in rows[0]['stats']}
        a['gap']={k:combine([(1,a['G'][k]),(-1,a['C'][k])]) for k in a['G']}
        out[name]=a
    print(n,RS,out['both']['gap']['Inner']['value'],flush=True)
    return dict(**out,flags=flags,seconds=sum(d['seconds'] for d in jobs.values()),
                minESS=min(d['weights']['Inner']['ESS'] for d in jobs.values()),
                maxRelative=max(d['weights']['Inner']['maxRelative'] for d in jobs.values()),
                minSign=min(d['weights']['Inner']['sign'] for d in jobs.values()),
                peakKiB=max(d['peakKiB'] for d in jobs.values()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('op',choices=['score','pool'])
    cli.add_argument('size',type=int,nargs='*')
    args=cli.parse_args()
    for n in args.size or [64,128]:
        assert n in (64,128)
        if args.op=='score':
            for i in (0,1):
                for p in 'GC':
                    for t in (0,1):
                        score(p,n,i,t)
        else:
            compact(OUTPUT/f'innerGrid{n}.json',pool(n))
