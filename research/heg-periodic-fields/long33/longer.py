# SPDX-License-Identifier: Apache-2.0
"""Longer guided comparisons of the two *unchanged* Shared trial states."""
import argparse
from pathlib import Path
import json
import resource
from time import monotonic
import numpy as np
from check import read,sha,prior,keep,key,OUT
from drift import rows,KEYS,audit,rhat,influence,write
from endpoints import anchor_contrast,compare
from sample import config,init,paths,measure,stat,checks,_motion,eq
from freshC import CrystalHalf
from fresh128 import Shared,point
from bridge import shifts

DATA=Path('long33')
WORK=Path('work/long33')

def ids():
    seen=prior()
    for f in OUT.glob('batch?/*.json'):
        r=read(f)
        if 'cfg' in r:
            keep(r,seen)
    return seen
def cfg(s,j,test):
    c=config(s,0,test)
    seed=94680000+100*j+10*int(s.crystal)+s.tw+1000000*test
    c.update(arm='longShared',rep=j,seed=seed,step=.078 if s.crystal else .068,leaps=11,
             chains=8,shift=seed+300000 if s.crystal else None,
             count=32 if test else 8192,burn=128 if test else 8192)
    if test and s.crystal:
        c.update(burn=2048,count=256)
    assert s.train.isdisjoint([c['seed'],c['shift']]) and c['guide']
    c['source'].update({str(p):sha(p) for p in [
        DATA/'longer.py',DATA/'launch.sh',*[Path('dilation33')/(k+'.py') for k in
        ['fresh128','freshC','tails','share33','ledger33']],*[OUT/(k+'.py') for k in
        ['endpoints','drift','check']]]})
    return c

def bank_stats(y,record):
    x=rows(y)
    g=influence(x)
    ss=(g*g).max((0,1))/(g*g).sum((0,1))
    rh=rhat(g)
    m=x.reshape(8,16,512,9).sum(2)
    block=dict(labels=KEYS,bank=record['bank'],chunks=m,squared=ss,rhat=rh,
               negative=np.count_nonzero(x[...,0]<0,axis=1))
    audit(block,record)
    return block

def probes(s,x,y,c,stats):
    n=x.shape[1]
    targets={tuple(a['index']) for a in stats['influence'].values() if a['squareShare']>.1}
    pick=[]
    if (s.crystal and s.tw) or not s.crystal:
        b=influence(rows(y))[:,:,KEYS.index('B')]
        for offset in (0,n//2):
            v=abs(b[:,offset:offset+n//2])
            i,j=np.unravel_index(v.argmax(),v.shape)
            pick.append((i,j+offset))
            targets.add((i,j+offset))
    ab=shifts(s.parent,len(x)*n,c['shift']) if s.crystal else None
    tests=[compare(s,x,y,i,j,ab) for i,j in sorted(targets)]
    return dict(tests=tests,pick=pick)

def run(j,p,t,test,seen):
    start=monotonic()
    k=key(p,t)+('test' if test else '')
    dest=DATA/f'batch{j}'/(k+'.json')
    bank=WORK/f'batch{j}'/(k+'.npz')
    s=CrystalHalf(t) if p=='C' else Shared(t)
    c=cfg(s,j,test)
    assert c['models']==read(OUT/'batch1'/(k+'.json'))['cfg']['models']
    assert c['binary']==read(OUT/'batch1'/(k+'.json'))['cfg']['binary']
    assert c['seed'] not in seen and c['shift'] not in seen
    assert not dest.exists() and not bank.exists()
    if not test:
        smoke=read(dest.with_name(key(p,t)+'test.json'))
        assert smoke['tests']['symmetry']<1e-6
    init(s,c)
    print(k,'start',c['seed'],flush=True)
    x,info=paths(s,c)
    sample=monotonic()-start
    print(k,'sampled',x.shape,round(sample,1),flush=True)
    y,base=measure(s,c,x)
    measured=monotonic()-start-sample
    if not test and p=='C' and t==1:
        diag=anchor_contrast(s,x,y,c)
        anchor=diag['maxReconstruction']
    else:
        from inspect12 import anchors
        _,anchor=anchors(s,x,y,c)
        diag=None
    d=stat(y,monotonic()-start)
    for name,row in base['stats'].items():
        eq(d['stats'][{'check':'weak0','Wide':'baseline'}.get(name,name)]['value'],row['value'])
    motion=_motion(x,k)
    if test and s.crystal:
        w=y[:,:,0]
        info['controlSign']=w.sum(1)/abs(w).sum(1)
        info['controlBragg']=y[:,:,7].mean(1)
        info['controlMass']=w.sum(1)
        if t==j==1:
            original=read(DATA/'failed-control.json')['propagation']['checkpoints']
            for old,new in zip(original[:5],info['checkpoints'][:5]):
                assert old['i']+128==new['i']+2048
                for field in ('target','order'):
                    np.testing.assert_array_equal(new[field],old[field])
            info['prefixChecks']=5
    tests=checks(s,x[1:2,-1]) if test else None
    points=probes(s,x,y,c,d) if not test else None
    if p=='G':
        point(s,x[:,-1],y[:,-1])
    if not test:
        tmp=bank.with_suffix('.partial')
        with tmp.open('xb') as f:
            np.savez(f,x=x,rows=y,meta=json.dumps(c))
        tmp.rename(bank)
    r=dict(**d,key=k,cfg=c,info=info,motion=motion,tests=tests,anchor=anchor,diagnostic=diag,
           bank=sha(bank) if not test else None,point=base['maxPointError'],points=points,
           sampleSeconds=sample,evalSeconds=measured)
    keep(r,seen)
    if not test:
        block=bank_stats(y,r)
        write(dest.with_name(k+'blocks.json'),block)
    r.update(seconds=monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    write(dest,r)
    print(k,'done',round(r['seconds'],1),*[d['stats'][v]['value'] for v in ['E','B','gainPrice']],d['flags'],flush=True)

def main():
    if not __debug__: raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('batch',type=int,choices=(1,2))
    ap.add_argument('stage',choices=('test','sample'))
    a=ap.parse_args()
    j=a.batch
    seen=ids()
    for test in (True,False):
        for p,t in [('C',1),('G',1),('C',0),('G',0)]:
            k=key(p,t)+('test' if test else '')
            dest=DATA/f'batch{j}'/(k+'.json')
            if test and a.stage=='sample':
                r=read(dest)
                assert r['tests'] and r['cfg']['count']==(256 if p=='C' else 32)
                keep(r,seen)
            elif test==(a.stage=='test'):
                run(j,p,t,test,seen)
if __name__=='__main__':
    main()
