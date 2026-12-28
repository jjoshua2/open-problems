# SPDX-License-Identifier: Apache-2.0
"""Score the two axes and the two joint trials on exactly the same endpoints."""
import argparse
from pathlib import Path
import time
import resource
import numpy as np

from onpath import bank
from coupled import BASIS,CAP
from fits import params,weights
from paths import DIR,TMP,grid,identity,key,path,sha,compact,enrich,eq,read,guard,panels,quality,average
from stats31 import ratio_rows,combine

CONTRAST=dict(rangeGain={'same':1,'short':-1},jointVsShort={'short':1,'joint':-1},
              jointVsSame={'same':1,'joint':-1},mixedVsJoint={'joint':1,'mixed':-1},
              mixedVsShort={'short':1,'mixed':-1},mixedVsSame={'same':1,'mixed':-1})


def dataset(rs,idx):
    n,i,g,p,t=idx
    if rs==31:
        assert i==0
        x,y,id=bank(31,p,3+g,t,True)
        return x,y[:,:,0],y[:,:,1],np.zeros(y.shape[:2]),None,id
    x,y,d,h=path(idx)
    return x,y[:,:,0],y[:,:,4],y[:,:,5],y[:,:,6],dict(key=key(*idx),sha256=h)


def meta(rs,idx):
    n,i,g,p,t=idx
    if rs==31:
        assert n==128 and i==0 and g in [0,1,2]
        name=f'wide{p}{3+g}1{t}'
        h=sha(Path('flex24/data')/(name+'.json'))
    else:
        assert rs==32
        name,d,h=identity(idx)
    return dict(key=name,sha256=h,fit=params(p)[1],program=sha(Path(__file__)))


def compact_fields(pack,x,rs):
    a,w,c=pack
    flat=x.reshape(-1,a.n,2)
    K=5.e5/(a.n*rs**2)
    ret=[]
    for j in range(0,len(flat),256):
        raw=a(flat[j:j+256],1,w)
        y=np.tanh((raw[:,:,0]-c)/CAP)
        grad=raw[:,:,2:]*(1-y*y)[:,:,None]
        M=K*(grad@grad.transpose(0,2,1))
        ret.append(np.concatenate([CAP*y,M.reshape(len(y),-1)],axis=1))
    return np.concatenate(ret).reshape(*x.shape[:2],-1)


def fields(z):
    m=len(BASIS)
    return z[:,:,:m],z[:,:,m:].reshape(*z.shape[:2],m,m)


def measures(w,e,u,z,seconds):
    J,M=fields(z)
    obj=dict(Wide=ratio_rows(e,w*np.exp(-2*u)))
    for l,k in enumerate(BASIS):
        rate=w*np.exp(2*(J[:,:,l]-u))
        obj[k]=ratio_rows(e+M[:,:,l,l],rate)
        obj['price'+k.capitalize()]=ratio_rows(M[:,:,l,l],rate)
    forms={k:{k:1} for k in obj}
    forms.update({'gain'+k.capitalize():{'Wide':1,k:-1} for k in BASIS})
    forms.update(CONTRAST)
    return enrich(obj,forms,seconds)


def score(rs,idx,pack):
    n,i,g,p,t=idx
    stamp=meta(rs,idx)
    k=stamp['key']
    out=DIR/f'contrast{k}.json'
    cache=TMP/f'contrast{k}.npy'
    if out.exists():
        d=read(out)
        assert d['stamp']==stamp and d['cache']==sha(cache)
        return
    tick=time.monotonic()
    x,w,e,u,P,src=dataset(rs,idx)
    assert src['key']==k and src['sha256']==stamp['sha256']
    z=compact_fields(pack,x,rs)
    J,M=fields(z)
    assert np.isfinite(z).all() and np.max(abs(J))<=CAP
    if P is not None:
        eq(J[:,:,1],u,1.e-9)
        eq(M[:,:,1,1],P,1.e-7)
    d=measures(w,e,u,z,time.monotonic()-tick)
    if rs==31:
        orig=read(Path('flex24/data')/('inner_'+k+'.json'))
        for j,f in [('Wide','Wide'),('Inner','short'),('gain','gainShort')]:
            eq(d['stats'][f]['value'],orig['stats'][j]['value'])
    else:
        orig=read(Path('flex24/data')/(k+'.json'))
        for j,f in [('Wide','Wide'),('priceForm','short')]:
            eq(d['stats'][f]['value'],orig['stats'][j]['value'])
    np.save(cache,z,allow_pickle=False)
    elapsed=time.monotonic()-tick
    compact(out,dict(key=k,stamp=stamp,cache=sha(cache),seconds=elapsed,
                       peakKiB=resource.getrusage(0).ru_maxrss,**d))
    print(k,elapsed,*(d['stats'][b]['value'] for b in ('rangeGain','jointVsShort','mixedVsJoint')),flush=True)


def cases(rs,reps):
    if rs==31:
        from itertools import product
        return product([128],[0],[0,1,2],'GC',[0,1])
    return grid(reps)


def heldout(jobs):
    result={}
    for tag,gg,tt in [('all',[0,1,2],[0,1]),('10',[0,1,2],[0]),('11',[0,1,2],[1]),
                     ('direct',[0],[0,1]),('guide',[1],[0,1]),('mala',[2],[0,1])]:
        G,C=[average([jobs[0,g,p,t] for g in gg for t in tt]) for p in 'GC']
        result[tag]=dict(G=G,C=C,gap={k:combine([(1,G[k]),(-1,C[k])]) for k in G})
    return result


def pool(rs,reps):
    datasets={}
    for idx in cases(rs,reps):
        n,i,g,p,t=idx
        stamp=meta(rs,idx)
        d=read(DIR/('contrast'+stamp['key']+'.json'))
        assert d['stamp']==stamp
        datasets.setdefault(n,{})[idx[1:]]=d
    out={}
    for n,jobs in datasets.items():
        z=heldout(jobs) if rs==31 else panels(jobs)
        out[n]=dict(panels=z,diagnostics=quality(jobs,'mixed'),
                    peakKiB=max(j['peakKiB'] for j in jobs.values()),seconds=sum(j['seconds'] for j in jobs.values()))
        for p in ['G','C','gap']:
            print(rs,n,p,*(z['all'][p][k]['value'] for k in BASIS),flush=True)
    compact(DIR/(f'contrasts{rs}_'+''.join(map(str,reps))+'.json'),out)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('op',choices=['score','pool'])
    ap.add_argument('rs',type=int,choices=[31,32])
    ap.add_argument('rep',type=int,nargs='*')
    args=ap.parse_args()
    assert (args.rs==32)==bool(args.rep)
    guard(args.rep)
    if args.op=='score':
        packs={}
        for idx in cases(args.rs,args.rep):
            n,i,g,p,t=idx
            if (p,n) not in packs:
                packs[p,n]=weights(p,n)
            score(args.rs,idx,packs[p,n])
    else:
        pool(args.rs,args.rep)
