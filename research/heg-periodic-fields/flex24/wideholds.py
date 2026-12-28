# SPDX-License-Identifier: Apache-2.0
"""Physical tail tests by sampler, with descriptive rejection-cluster counts."""
import time
import resource
import numpy as np

from stats31 import combine,ratio_rows,summarize
from train import OUTPUT,compact
from onpath import bank

LABELS=['direct','guide','mala']


def measure(rs,i,t):
    _,y,source=bank(rs,'G',i,t)
    w,e,T,b=y[:,:,:4].transpose(2,0,1)
    q=y[:,:,15]
    mark=q>30
    # Exactly repeated q is a proxy for a rejected transition.
    same=np.pad(q[:,1:]==q[:,:-1],[(0,0),(1,0)])
    entries=mark&~same
    lengths=[]
    for j,k in zip(*np.nonzero(entries)):
        a=1
        while k+a<len(q[j]) and same[j,k+a]:
            a+=1
        lengths.append(a)
    assert sum(lengths)==mark.sum()
    cols=dict(p30=mark,hardE=mark*(e+(30963 if rs==31 else 30065)),hardB=mark*b,bulkB=(~mark)*b,
              p10=q>10,p60=q>60,E=e,B=b)
    series={k:ratio_rows(v,w) for k,v in cols.items()}
    d=summarize(series)
    r=d['stats']
    if i%3==2:
        ix=np.arange(12).reshape(3,2,2).transpose(0,2,1).ravel()
        alt=summarize({k:v[ix] for k,v in series.items()})['stats']
        for k,s in r.items():
            s['steps']=alt[k]['start']
    return dict(**source,stats=r,visits=mark.sum(1),runs=entries.sum(1),longest=max([0]+lengths),
            squared=sum(n*n for n in lengths),maxQ=q.max(),repeats=same.sum())


def combineJobs(jobs):
    names=list(jobs[0]['stats'])
    r={k:combine([(1/len(jobs),j['stats'][k]) for j in jobs]) for k in names}
    if 'steps' in jobs[0]['stats']['p30']:
        for k in r:
            a=np.array([j['stats'][k]['steps'] for j in jobs])
            r[k]['steps']=[a[:,0].mean(),np.linalg.norm(a[:,1])/len(jobs)]
    return dict(stats=r,visits=sum(np.sum(j['visits']) for j in jobs),
        runs=sum(np.sum(j['runs']) for j in jobs),longest=max(j['longest'] for j in jobs),
        occupiedChains=sum(np.sum(j['visits']>0) for j in jobs),
        squared=sum(j['squared'] for j in jobs),repeats=sum(j['repeats'] for j in jobs))


def report(rs):
    jobs=[measure(rs,i,t) for i in range(6) for t in (0,1)]
    out={}
    for tag,tw in [('both',(0,1)),('10',(0,)),('11',(1,))]:
        a={k:combineJobs([jobs[2*i+t] for i in [j,j+3] for t in tw]) for j,k in enumerate(LABELS)}
        differences={}
        for name in ['direct','mala']:
            r,g=a[name]['stats'],a['guide']['stats']
            differences[name]={k:combine([(1,r[k]),(-1,g[k])]) for k in r}
            v=differences[name]['p30']
            print(rs,tag,name,v['value'],v['maxBlockSE'],flush=True)
        out[tag]=dict(**a,differences=differences)
    return dict(**out,jobs=jobs)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    start=time.monotonic()
    out={rs:report(rs) for rs in (31,32)}
    compact(OUTPUT/'wideholds.json',dict(data=out,seconds=time.monotonic()-start,
            peakKiB=resource.getrusage(0).ru_maxrss))
