# SPDX-License-Identifier: Apache-2.0
"""Where does the paired change in Bragg intensity come from?"""
from itertools import product
from pathlib import Path
import time
import argparse
import resource
import numpy as np

from angular import A2
from order import geometry
from contrast import fields,meta
from paths import grid,quality,panels,guard,eq,TMP,DIR,WORK,sha,compact,enrich,read
from stats31 import ratio_rows

STRIDE=16
ARMS=['Wide','Short','Mixed']
DIRECTIONS=[('Short','Wide'),('Mixed','Short'),('Mixed','Wide')]
EDGE=[1.44,2.,3.4]
SHELLS=['in','ring','outer','rest']


def observe(x):
    n=x.shape[1]
    L,groups,edges,safe=geometry(n)
    assert safe>np.sqrt(A2)*max(EDGE)
    star=groups['Bragg']
    ref=np.array([[np.sqrt(.75),-.5],[.5,np.sqrt(.75)]])
    rot=star@ref.T
    i,j=np.triu_indices(n,1)
    f=x@np.linalg.inv(L)
    d=f[:,i]-f[:,j]
    d=(d-np.rint(d))@L
    r2=(d*d).sum(2)/A2
    power=np.cos(d@star.T).mean(2)
    axis=np.cos(d@rot.T).mean(2)
    bin_=np.searchsorted(np.square(EDGE),r2,side='right')
    out={name:2*((bin_==l)*power).sum(1)/n**2 for l,name in enumerate(SHELLS)}
    br=sum(out.values())+1/n
    for q in ['Bragg','quarter','minimum','background']:
        out[q]=np.square(abs(np.exp(1j*x@groups[q].T).mean(1))).mean(1)
    eq(br,out['Bragg'],2.e-12)
    # Restrict the rotated null to a complete disk. It is not a reciprocal vector
    # of the simulation torus. Subtracting it cancels the isotropic pair density.
    for label,lo,hi in [('near',.75,1.25),('far',2.1,3.4)]:
        mask=(r2>=lo*lo)&(r2<hi*hi)
        out[label+'Count']=mask.sum(1)*2/n
        out[label+'Num']=((power-axis)*mask).sum(1)*2/n
    return out


def job(idx):
    n,i,g,p,t=idx
    c=meta(32,idx)
    k=c['key']
    target=DIR/f'order{k}.json'
    src=read(DIR/f'contrast{k}.json')
    audit=read(DIR/f'audit{k}.json')
    assert c==src['stamp']
    assert src['cache']==sha(TMP/f'contrast{k}.npy')
    assert audit['bank']==sha(WORK/(k+'.npz'))
    stamp=dict(c=c,stride=STRIDE,code=sha(Path(__file__)),source=src['cache'],bank=audit['bank'])
    if target.exists():
        j=read(target)
        assert j['stamp']==stamp
        return j
    tick=time.monotonic()
    cut=slice(STRIDE//2,None,STRIDE)
    with np.load(WORK/(k+'.npz'),allow_pickle=False) as bank:
        x=bank['x'][:,cut].copy()
        y=bank['rows'][:,cut].copy()
    V,M=fields(np.load(TMP/f'contrast{k}.npy',allow_pickle=False)[:,cut])
    w,U=y[:,:,0],y[:,:,5]
    eq(V[:,:,1],U,1.e-9)
    chunks=[observe(z) for z in np.array_split(x.reshape(-1,n,2),96)]
    obs={key:np.concatenate([v[key] for v in chunks]).reshape(w.shape) for key in chunks[0]}
    eq(obs['Bragg'],y[:,:,7],1.e-10)
    ratios={}
    for arm,log in zip(ARMS,[-U,np.zeros_like(U),V[:,:,3]-U]):
        mass=w*np.exp(2*log)
        for name,u in obs.items():
            if name.endswith('Num'):
                label=name[:-3]
                den=obs[label+'Count']
                ratios[arm+label]=np.stack([mass*u,mass*den],axis=-1)
            else:
                ratios[arm+name]=ratio_rows(u,mass)
    forms={k:{k:1} for k in ratios}
    for a,b in DIRECTIONS:
        for field in [s[len(a):] for s in ratios if s.startswith(a)]:
            forms[a+'-'+b+field]={a+field:1,b+field:-1}
    d=enrich(ratios,forms,time.monotonic()-tick)
    for f in ARMS+[a+'-'+b for a,b in DIRECTIONS]:
        values=lambda l:d['stats'][f+l]['value'][0]
        eq(values('Bragg'),sum(values(l) for l in SHELLS)+(1/n if f in ARMS else 0.),3.e-12)
    out=dict(**d,stamp=stamp,key=k,seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    assert out['key']==c['key']
    compact(target,out)
    print(k,out['seconds'],out['stats']['Mixed-Widefar']['value'],flush=True)
    return out


def study(reps):
    out={}
    for n in (64,128):
        jobs={idx[1:]:job(idx) for idx in grid(reps,[n])}
        assert len({d['key'] for d in jobs.values()})==len(jobs)
        v=panels(jobs)
        # Keep all by-job statistics. The pooled report singles out changes across
        # the direct, guided and twist averages to keep the serialized size small.
        sums={}
        for label in ['all','10','11','direct','guide']+[f'rep{i}' for i in reps]:
            sums[label]={p:{k:j for k,j in v[label][p].items() if label=='all' or
                    k.endswith(('Bragg','far','near','minimum'))} for p in 'GC'}
        out[n]=dict(panels=sums,diagnostics=quality(jobs,'MixedBragg'),
                 seconds=sum(j['seconds'] for j in jobs.values()),peakKiB=max(j['peakKiB'] for j in jobs.values()))
        for p in 'GC':
            print(n,p,*(v['all'][p][s]['value'] for s in ['WideBragg','Mixed-WideBragg','Widefar','Mixed-Widefar']))
    compact(DIR/('order'+''.join(map(str,reps))+'.json'),out)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('rep',type=int,nargs='+')
    args=ap.parse_args()
    guard(args.rep)
    study(args.rep)
