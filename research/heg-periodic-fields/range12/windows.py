# SPDX-License-Identifier: Apache-2.0
"""Choose using 31 only. Transfer on fresh guided Mixed banks at both sizes."""
from itertools import product
import argparse
import resource
import time
import numpy as np
from pathlib import Path
from windowfit import SCALES,RIDGES,evaluate,pack
from paths import DIR,TMP,WORK,read,sha,compact,quality,eq,enrich,average
from contrast import fields,heldout
from stats31 import combine,ratio_rows
from confirm12 import name


def lookup(rs,n,p,t,i):
    if rs==31:
        k=f'wide{p}{i+3}1{t}'
        arch=WORK/(k+'.npz')
        tag=DIR/f'contrast{k}.json'
        z=read(tag)
        assert z['stamp']['sha256']==sha(Path('flex24/data')/(k+'.json'))
        assert z['cache']==sha(TMP/f'contrast{k}.npy')
    else:
        k=name(n,p,t,i,'mixed')
        arch=TMP/(k+'.npz')
        tag=DIR/(k+'.json')
        z=read(tag)
        assert z['bank']==sha(arch)
        assert z['cfg']['models'][-1]==sha(DIR/f'fit{p}.json')
    return k,tag,arch,z


def chosen():
    file=DIR/'windows31.json'
    d=read(file)
    assert d['script']==sha(Path(__file__))
    return d['selection'],sha(file)


def job(rs,n,p,t,i,bundles,choice,prior):
    start=time.monotonic()
    k,tag,arch,orig=lookup(rs,n,p,t,i)
    target=DIR/f'win{k}.json'
    cfg=dict(fits={str(s):u[-1] for s,u in bundles.items()},source=sha(tag),
             selection=prior,script=sha(Path(__file__)),bank=sha(arch))
    if target.exists():
        j=read(target)
        assert j['cfg']==cfg
        return j
    with np.load(arch,allow_pickle=False) as a:
        x=a['x']
        y=a['rows']
    assert x.shape==(12,4096,n,2) and x.dtype==y.dtype==np.float64
    w=y[:,:,0]
    if rs==31:
        V,M=fields(np.load(TMP/f'contrast{k}.npy',allow_pickle=False))
        e=y[:,:,1]
        mixed=V[:,:,3]
        price=M[:,:,3,3]
    else:
        e=y[:,:,4]
        mixed=y[:,:,5]
        price=y[:,:,6]
        w=w*np.exp(-2*mixed)
    obj=dict(Wide=ratio_rows(e,w),Mixed=ratio_rows(e+price,w*np.exp(2*mixed)))
    forms=dict(Wide=dict(Wide=1),Mixed=dict(Mixed=1))
    measured={}
    for s,bundle in bundles.items():
        v=evaluate(bundle,x,rs)
        for j,ridge in enumerate(RIDGES):
            field=f's{s}{ridge}'
            meas=obj[field]=ratio_rows(e+v[:,:,j,1],w*np.exp(2*v[:,:,j,0]))
            forms[field]={field:1}
            forms['gain'+field]={'Mixed':1,field:-1}
            measured[field]=meas
        base=f's{s}base'
        low=f's{s}low'
        forms[f'lessDamping{s}']={base:1,low:-1}
    if rs==31:
        for a,b in product(measured,repeat=2):
            if a<b:
                forms[a+'Vs'+b]={b:1,a:-1}
    else:
        obj['selected']=measured[choice]
        forms.update(selected=dict(selected=1),gain=dict(Mixed=1,selected=-1))
        for s in [54,84]:
            forms[f'over{s}']={f's{s}base':1,'selected':-1}
        obj['local']=ratio_rows(y[:,:,1],y[:,:,0])
        forms['vsLocal']=dict(local=1,selected=-1)
    stats=enrich(obj,forms,time.monotonic()-start)
    eq(stats['stats']['Mixed']['value'],orig['stats']['mixed' if rs==31 else 'priceForm']['value'])
    eq(stats['stats']['Wide']['value'],orig['stats']['Wide']['value'])
    out=dict(key=k,cfg=cfg,**stats,seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(target,out)
    print(k,out['seconds'],[round(stats['stats']['gain'+a]['value'][0],4) for a in measured],flush=True)
    return out


def common(jobs,ii,tt):
    fields=set.intersection(*(set(d['stats']) for d in jobs.values()))
    def arm(p):
        return {f:combine([(1/(len(ii)*len(tt)),jobs[p,i,t]['stats'][f])
                           for i,t in product(ii,tt)]) for f in sorted(fields)}
    G,C=map(arm,'GC')
    return dict(G=G,C=C,gap={f:combine([(1,G[f]),(-1,C[f])]) for f in G})


def study(rs,n,reps):
    sel,h=chosen() if rs==32 else ({'G':None,'C':None},None)
    jobs={}
    for p in 'GC':
        ss=SCALES if rs==31 else sorted({54,84,int(sel[p][1:3])})
        bundles={s:pack(n,p,s) for s in ss}
        for i,t in product(reps,[0,1]):
            jobs[p,i,t]=job(rs,n,p,t,i,bundles,sel[p],h)
    if rs==31:
        pools=heldout({(0,i,p,t):v for (p,i,t),v in jobs.items()})
        for p in 'GC':
            row=pools['all'][p]
            sel[p]=min([f's{s}{r}' for s,r in product(SCALES,RIDGES)],key=lambda k:row[k]['value'][0])
            print('choice',p,sel[p],row['gain'+sel[p]]['value'],flush=True)
        out=DIR/'windows31.json'
    else:
        pools={k:common(jobs,ii,tt) for k,ii,tt in [
               ('all',reps,[0,1]),('10',reps,[0]),('11',reps,[1])]+[(f'rep{i}',[i],[0,1]) for i in reps]}
        for p in 'GC':
            print(n,p,sel[p],pools['all'][p]['selected']['value'],pools['all'][p]['gain']['value'],flush=True)
        out=DIR/(f'windows32_{n}_'+''.join(map(str,reps))+'.json')
    compact(out,dict(selection=sel,prior=h,script=sha(Path(__file__)),panels=pools,
             diagnostics=quality(jobs,'Mixed' if rs==31 else 'selected'),
             peakKiB=max(j['peakKiB'] for j in jobs.values()),seconds=sum(j['seconds'] for j in jobs.values())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('rs',type=int,choices=[31,32])
    ap.add_argument('n',type=int,choices=[64,128])
    ap.add_argument('rep',type=int,nargs='*')
    args=ap.parse_args()
    assert len(set(args.rep))==len(args.rep)
    if args.rs==31:
        assert args.n==128 and not args.rep
    else:
        assert args.rep
    study(args.rs,args.n,args.rep if args.rs==32 else [0,1,2])
