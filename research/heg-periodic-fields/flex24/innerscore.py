# SPDX-License-Identifier: Apache-2.0
"""Paired test of the second radial scale, with the constant multiplier control."""
import argparse
import json
from pathlib import Path
import resource
import time
import numpy as np

from angular import CAP
from innerfit import S,Inner
from onpath import bank
from stats31 import ratio_rows,summarize,combine
from train import OUTPUT,compact,sha

FIELDS=['Wide','Inner','Scale','gain','rescale','extra','price','delta','Bragg','B']
TRIPLETS=[(31,3),(32,0),(32,3)]


def read(path):
    return json.loads(path.read_bytes())


def name(p,rs,i,t):
    return ('wide' if rs==31 else 'rs32')+f'{p}{i}1{t}'


def parms(p):
    params=OUTPUT/f'inner{p}.json'
    fit=read(params)
    assert (fit['scale'],fit['cap'],fit['phase'],fit['n'],fit['rs'])==(S,CAP,p,128,31)
    for f,h in fit['code'].items():
        assert sha(Path(f))==h
    assert fit['wide']==sha(OUTPUT/('wide'+p+'.json'))
    jobs=fit['jobs']
    assert len(jobs)==6 and {j['key'] for j in jobs}=={name(p,31,i,t) for i in range(3) for t in (0,1)}
    for j in jobs:
        assert j['sha256']==sha(OUTPUT/(j['key']+'.json'))
    return fit,sha(params)


def shifts(a,x,y,fit,rs):
    f=fit['fit']
    w=np.array([f['w']])
    u=fit['scalar']['delta']
    assert abs(u)<=.5
    k=5.e5/(128*rs**2)
    raw=x.reshape(-1,128,2)
    v=[]
    for j in range(0,len(raw),512):
        z,g2=a.correction(raw[j:j+512],w,[f['offset']])
        v.append(np.stack([z[:,0,0],k*g2[:,0]],axis=1))
    J,P=np.concatenate(v).reshape(12,4096,2).transpose(2,0,1)
    assert np.max(abs(J))<=CAP and np.min(P)>=0
    return J,P,u*y[:,:,7],u*u*y[:,:,10]


def score(a,p,rs,i,t):
    start=time.monotonic()
    fit,h=parms(p)
    src=name(p,rs,i,t)
    out=OUTPUT/('inner_'+src+'.json')
    card=OUTPUT/(src+'.json')
    stamp=dict(parent=sha(card),params=h,code=sha(Path(__file__)))
    if out.exists():
        assert read(out)['stamp']==stamp
        return
    x,y,source=bank(rs,p,i,t,True)
    assert source['key']==src and source['sha256']==stamp['parent']
    J,P,A,C=shifts(a,x,y,fit,rs)
    w,e=y[:,:,0],y[:,:,1]
    v=w*np.exp(2*J)
    items=dict(Wide=ratio_rows(e,w),Inner=ratio_rows(e+P,v),
               Scale=ratio_rows(e+C,w*np.exp(2*A)),price=ratio_rows(P,v),
               delta=ratio_rows(J,w),Bragg=ratio_rows(y[:,:,13],v),B=ratio_rows(y[:,:,3],w))
    forms={k:{k:1} for k in items}
    forms.update(gain={'Wide':1,'Inner':-1},rescale={'Wide':1,'Scale':-1},extra={'Scale':1,'Inner':-1})
    d=summarize(items,forms)
    r=d['stats']
    np.testing.assert_allclose(r['Wide']['value'],read(card)['stats']['E']['value'],rtol=0.,atol=2.e-7)
    if i%3==2:
        order=np.arange(12).reshape(-1,2,2).transpose(0,2,1).ravel()
        alt=summarize({k:y[order] for k,y in items.items()},forms)
        for k,s in r.items():
            s['steps']=alt['stats'][k]['start']
    elapsed=time.monotonic()-start
    flags=[]
    for k,z in r.items():
        z['ESSperSecond']=w.size/(max(z['tau'],1)*elapsed)
        z['maxBlockSE']=max(z['blocks'].values())
        for tag in ('time','start','steps'):
            if tag in z and abs(z[tag][0])>max(3*z[tag][1],1.e-8):
                flags.append([k,tag,z[tag]])
        if z['lagLimit']:
            flags.append([k,'lagLimit'])
    for key,vv in d['weights'].items():
        if vv['ESS']<.25 or vv['maxRelative']>100. or vv['sign']<.2:
            flags.append([key,'weights',vv])
    compact(out,dict(stamp=stamp,**d,seconds=elapsed,peakKiB=resource.getrusage(0).ru_maxrss,
            logRange=[J.min(),J.max()],maxPrice=P.max(),flags=flags))
    print(src,elapsed,r['gain']['value'],r['rescale']['value'],flush=True)


def group(jobs,ii,tt):
    def arm(p):
        v=[jobs[p,i,t] for i in ii for t in tt]
        return {k:combine([(1/len(v),j['stats'][k]) for j in v]) for k in FIELDS}
    g,c=arm('G'),arm('C')
    d={k:combine([(1,g[k]),(-1,c[k])]) for k in FIELDS}
    return dict(G=g,C=c,gap=d)


def pooled(rs,ii):
    jobs={}
    flags={}
    for p in 'GC':
        fit,h=parms(p)
        seen=set()
        for j in fit['jobs']:
            seen.update(read(OUTPUT/(j['key']+'.json'))['motion']['chainIDs'])
        for i in ii:
            for t in (0,1):
                key=name(p,rs,i,t)
                path=OUTPUT/(key+'.json')
                ids=read(path)['motion']['chainIDs']
                assert len(set(ids))==12 and seen.isdisjoint(ids)
                seen.update(ids)
                d=read(OUTPUT/('inner_'+key+'.json'))
                assert d['stamp']==dict(parent=sha(path),params=h,code=sha(Path(__file__)))
                if d['flags']:
                    flags[key]=d['flags']
                jobs[p,i,t]=d
    result={label:group(jobs,jj,tt) for label,jj,tt in [
        ('both',ii,[0,1]),('10',ii,[0]),('11',ii,[1]),
        ('direct',[i for i in ii if i%3==0],[0,1]),('guide',[i for i in ii if i%3==1],[0,1]),
        ('mala',[i for i in ii if i%3==2],[0,1])]}
    vals=result['both']
    print(rs,ii,*(vals[p]['gain']['value'] for p in ['G','C']),vals['gap']['Inner']['value'],flush=True)
    return dict(**result,flags=flags,seconds=sum(j['seconds'] for j in jobs.values()),
        peakKiB=max(j['peakKiB'] for j in jobs.values()),
        minESS=min(j['weights']['Inner']['ESS'] for j in jobs.values()),
        maxRelative=max(j['weights']['Inner']['maxRelative'] for j in jobs.values()),
        minSign=min(j['weights']['Inner']['sign'] for j in jobs.values()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('op',choices=['score','pool'])
    args=cli.parse_args()
    if args.op=='score':
        a=Inner()
        for rs,rep in TRIPLETS:
            for i in range(rep,rep+3):
                for p in 'GC':
                    for t in (0,1):
                        score(a,p,rs,i,t)
            pooled(rs,list(range(rep,rep+3)))
    else:
        groups={f'{rs}_{rep}':pooled(rs,list(range(rep,rep+3))) for rs,rep in TRIPLETS}
        groups['32_all']=pooled(32,list(range(6)))
        compact(OUTPUT/'innerPool.json',groups)
