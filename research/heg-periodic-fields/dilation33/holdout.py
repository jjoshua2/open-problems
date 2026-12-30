# SPDX-License-Identifier: Apache-2.0
"""Paired energy of two locked updates on a fresh, unchanged parent sample."""
from itertools import product
from pathlib import Path
import argparse
import time
import resource
import numpy as np
from trial33 import Trial,OUT
from sample import load,sha,compact,read,eq,enrich,ratio_rows

def run(n,p,t,r):
    tick=time.monotonic()
    assert r%3==2
    x,y,base=load('carry',n,p,t,r)
    trial=Trial(n,p,t,'local')
    file=OUT/f'fit{n}{p}.json'
    fit=read(file)
    dest=OUT/('test'+base['key']+'.json')
    meta=dict(reference=sha(OUT/(base['key']+'.json')),model=sha(file),code=sha(Path(__file__)))
    if dest.exists():
        assert read(dest)['meta']==meta
        return
    for job in fit['jobs']:
        source=read(OUT/(job['key']+'.json'))
        assert not set(source['motion']['chainIDs']).intersection(base['motion']['chainIDs'])
        assert source['cfg']['seed']!=base['cfg']['seed']
    z=x.reshape(-1,n,2)
    raw=[]
    for j in range(0,len(z),256):
        a,b,c=trial.layers(z[j:j+256],1)
        raw.append(np.c_[b[:,0],trial.K*(b[:,2:]**2).sum(1),
                         c[:,0],trial.K*(c[:,2:]**2).sum(1)])
    u0,p0,u1,p1=np.concatenate(raw).reshape(12,4096,4).transpose(2,0,1)
    w,e,T,B,old,U,P,br,pin,qi=y.transpose(2,0,1)
    eq(u0,U)
    eq(p0,P)
    delta=fit['scalar']['delta']
    assert abs(delta)<=.5 and abs(u1).max()<=fit['cap']
    obj=dict(E=ratio_rows(e,w),Bragg=ratio_rows(br,w))
    for key,u,price in [('scalar',U*delta,P*delta**2),('local',u1,p1)]:
        tilt=w*np.exp(2*u)
        obj[key]=ratio_rows(e+price,tilt)
        obj[key+'Price']=ratio_rows(price,tilt)
        obj[key+'Bragg']=ratio_rows(br,tilt)
    forms={k:{k:1} for k in obj}
    forms.update(localGain={'E':1,'local':-1},scalarGain={'E':1,'scalar':-1},extra={'scalar':1,'local':-1})
    summary=enrich(obj,forms,base['seconds']+time.monotonic()-tick)
    eq(summary['stats']['E']['value'],base['stats']['E']['value'])
    compact(dest,dict(meta=meta,key=base['key'],seconds=time.monotonic()-tick,
                      peakKiB=resource.getrusage(0).ru_maxrss,**summary))
    print(base['key'],*[summary['stats'][k]['value'] for k in ('localGain','scalarGain','extra')],flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('rep',type=int)
    ap.add_argument('sizes',type=int,nargs='+',choices=(64,128))
    args=ap.parse_args()
    for n,p,t in product(args.sizes,'GC',(0,1)):
        run(n,p,t,args.rep)
