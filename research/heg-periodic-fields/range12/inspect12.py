# SPDX-License-Identifier: Apache-2.0
"""Replay the saved shifts and test weak kinetic equations on every trajectory."""
import argparse
import itertools
import resource
import time
from pathlib import Path
import numpy as np
from innerdirect import State
from bridge import shifts,log_gaussian
from bounded import MASS
from umbrella import q
from paths import DIR,TMP,BASE,grid,identity,path,enrich,read,sha,compact,eq,guard,panels,quality
from stats31 import combine,ratio_rows


def anchors(s,X,y,cfg):
    # Reconstruct proposals using the *undressed* base gradients at each anchor.
    p=s.parent
    m,t,n,_=X.shape
    points=X.reshape(-1,n,2)
    if s.crystal:
        a,h=shifts(p,len(points),cfg['shift'])
    out=[]
    maxerr=0.
    for j in range(0,len(points),256):
        sl=slice(j,j+256)
        x=points[sl]
        if s.crystal:
            half=h[sl,None,:]/2
            mid=x-a[sl,None,None]*half
            states=[p.ev(z) for z in (mid,mid-half,mid+half)]
            factors=np.array([1+q(z)/(3*n) for z in states])
            bases=2*np.array([z[:,0] for z in states])
            bases[0]+=np.log(MASS)+log_gaussian(p,h[sl])
            bases[1:]+=np.log((1-MASS)/2)
            den=np.logaddexp.reduce(bases)
            raw=states[1][:,1]*states[2][:,1]*np.exp(states[1][:,0]+states[2][:,0]-den)
            # sum F_b exp(base_b) / sum exp(base_b)
            bar=np.exp(np.logaddexp.reduce(bases+np.log(factors))-den)
            F=factors[np.where(a[sl]==0,0,np.where(a[sl]<0,1,2)),np.arange(len(x))]
        else:
            F=bar=1+q(p.ev(x))/(3*n)
            raw=np.ones(len(x))
        if j%t==0:
            test=1+q(p.ev(x))/(3*n)
            maxerr=max(maxerr,float(np.max(abs(test-F)/(1+test))))
        out.append(np.stack([raw,bar,F],axis=1))
    assert maxerr<1.e-6,maxerr
    z=np.vstack(out).reshape(m,t,3)
    raw,bar,F=z.transpose(2,0,1)
    eq(raw/bar if cfg['guide'] else raw,y[:,:,0],1.e-8)
    eq(1/F if cfg['guide'] else 1.,y[:,:,8],2.e-7)
    assert bar.min()>=1-1.e-8
    return z,maxerr


def run(idx):
    k,d,h=identity(idx)
    digest=sha(Path('work/flex24')/(k+'.npz'))
    target=DIR/f'audit{k}.json'
    cache=TMP/f'audit{k}.npy'
    if target.exists() and cache.exists():
        a=read(target)
        assert a['source']==h and a['script']==sha(Path(__file__)) and a['cache']==sha(cache)
        assert a['bank']==digest
        return
    st=time.monotonic()
    X,y,d,h=path(idx)
    n,i,g,p,t=idx
    s=State(n,p,t)
    assert d['cfg']['models']==s.models
    w,e,T,B,old,U,P,br,pin,qi=y.transpose(2,0,1)
    z,err=anchors(s,X,y,d['cfg'])
    raw,bar,F=z.transpose(2,0,1)
    R=e-old-P
    tail=qi>30
    repeated=np.pad(qi[:,1:]==qi[:,:-1],[(0,0),(1,0)])
    rows=dict(E=e,T=T,B=B,priceForm=old+P,Bragg=br,weak0=R,
              weak1=R*U-P,reverse=np.exp(-2*U)*(R+2*P),price=P,log=U)
    obj={k:ratio_rows(v,w) for k,v in rows.items()}
    obj.update(Wide=ratio_rows(old,w*np.exp(-2*U)),
               tail=ratio_rows(tail,pin),parentTail=ratio_rows(F>11,pin),
               anchor=ratio_rows(e,raw*pin),anchorB=ratio_rows(B,raw*pin))
    forms={k:{k:1} for k in obj}
    forms.update(gain=dict(Wide=1,E=-1),gainPrice=dict(Wide=1,priceForm=-1),
                 anchorDiff=dict(anchor=1,E=-1),anchorDiffB=dict(anchorB=1,B=-1))
    checks=['weak0','weak1','reverse','anchorDiff','anchorDiffB','B']
    result=enrich(obj,forms,d['seconds'],checks)
    for tag,r in d['stats'].items():
        v=result['stats']['weak0' if tag=='check' else tag]
        for f in ['value','start','time']:
            eq(v[f],r[f])
    np.save(cache,z,allow_pickle=False)
    ext=dict(occ=int(tail.sum()),chainsHit=int(tail.any(1).sum()),distinct=int((tail&~repeated).sum()),
             maxq=qi.max(),maxF=F.max(),maxBar=bar.max(),anchorError=err,
             minAccept=np.min(d['info']['accept'],1),meanAccept=np.mean(d['info']['accept'],1),
             maxHold=max(d['motion']['longestHolds']),frequency=d['motion']['minFrequency'])
    compact(target,dict(key=k,source=h,bank=digest,cache=sha(cache),script=sha(Path(__file__)),**result,**ext,
                        seconds=time.monotonic()-st,peakKiB=resource.getrusage(0).ru_maxrss))
    print(k,time.monotonic()-st,result['stats']['weak0']['value'],len(result['flags']),flush=True)


def summary(reps):
    seen=guard(reps)
    data={}
    for n in (64,128):
        jobs={}
        wall=0.
        peak=0
        for idx in grid(reps,[n]):
            k,d,h=identity(idx)
            a=read(DIR/f'audit{k}.json')
            assert a['source']==h and a['script']==sha(Path(__file__))
            jobs[idx[1:]]=a
            wall+=d['seconds']
            peak=max(peak,d['peakKiB'])
        main=panels(jobs)
        for i in reps:
            orig=read(Path('flex24/data')/f'newInnerPool{n}r{i}.json')
            for p,z in orig.items():
                for field,v in z.items():
                    eq(v['value'],main[f'rep{i}'][p]['weak0' if field=='check' else field]['value'])
        diff={}
        for name in ('all','10','11'):
            both=[0,1]
            tt=both if name=='all' else [int(name)-10]
            def test(p,field):
                return combine([((1-2*g)/(len(tt)*len(reps)),jobs[i,g,p,t]['stats'][field])
                                  for i,g,t in itertools.product(reps,both,tt)])
            diff[name]={p:{f:test(p,f) for f in ('E','Bragg','price','tail','parentTail','weak0')}
                        for p in ['G','C']}
        data[n]=dict(panels=main,difference=diff,diagnostics=quality(jobs,'E'),seconds=wall,
                     peakKiB=peak,draws=len(jobs)*12*4096)
        print(n,main['all']['gap']['E']['value'],main['all']['gap']['E']['maxBlockSE'],flush=True)
    compact(DIR/('direct'+''.join(map(str,reps))+'.json'),
       dict(data=data,uniqueIDs=seen,files={f:sha(Path(f)) for f in (*BASE,'range12/paths.py','range12/inspect12.py')}))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('op',choices=['run','pool'])
    ap.add_argument('rep',nargs='+',type=int)
    args=ap.parse_args()
    if args.op=='run':
        guard(args.rep)
        for idx in grid(args.rep):
            run(idx)
    else:
        summary(args.rep)
