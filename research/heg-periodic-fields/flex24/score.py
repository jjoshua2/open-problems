# SPDX-License-Identifier: Apache-2.0
"""Evaluate exact positive-factor energy changes on held-out pinned draws."""
import argparse
import json
from pathlib import Path
import resource
import time
import numpy as np

from angular import Angular, TYPES, CAP
from stats31 import combine, ratio_rows, summarize
from train import K, MODELS, OUTPUT, load, register, sha, compact

GAIN=['gain'+k for k in TYPES]+['extra','angular']
FIELDS=['E','T','B',*TYPES,*GAIN,'price','shiftedT','log']


def candidate(p,n):
    path=OUTPUT/('angular'+p+'.json')
    d=json.loads(path.read_bytes())
    a=Angular(n)
    assert d['labels']==a.labels and d['cap']==CAP and d['digest']==MODELS[p]
    assert d['n']==128 and d['parent']==f'mx{p}flex' and d['rs']==31
    assert [j['key'] for j in d['jobs']]==[f'mx{p}128r31A{i}1{t}' for i in range(5) for t in (0,1)]
    for j in d['jobs']:
        assert j['stats']==sha(Path('motion/data','stats_'+j['key']+'.json'))
    W=np.array([d[k]['w'] for k in TYPES])
    off=np.array([d[k]['offset']*n/128 for k in TYPES])
    assert W.shape==(len(TYPES),len(a.labels))
    return a,W,off,d,sha(path)


def evaluate(x,pack):
    a,W,b=pack[:3]
    m,t,n,dim=x.shape
    assert n==a.n and dim==2
    x=x.reshape(-1,n,2)
    result=[]
    for i in range(0,len(x),2048):
        rows,price=a.correction(x[i:i+2048],W,b)
        assert np.max(abs(rows[:,:,0])) <= CAP
        result.append(np.stack([rows[:,:,0],price*(5.e5/(31**2*n))],axis=1))
    return np.concatenate(result).reshape(m,t,2,len(TYPES))


def energy(y,v,seconds,mala):
    # The same denominator and numerator chains enter every contrast.
    w,e,t,b=y[:,:,:4].transpose(2,0,1)
    obj={k:ratio_rows(a,w) for k,a in zip(('E','T','B'),(e,t,b))}
    weights=[]
    for j,name in enumerate(TYPES):
        z=v[:,:,0,j]
        f=np.exp(2*z)
        p=v[:,:,1,j]
        weights.append(dict(minRatio=float(f.min()),maxRatio=float(f.max()),
                     ESS=f.mean()**2/(f*f).mean(),maxPrice=float(p.max()),
                     cappedFraction=float(np.mean(abs(z)>.9*CAP))))
        obj[name]=ratio_rows(e+p,w*f)
    obj.update(price=ratio_rows(p,w*f),shiftedT=ratio_rows(t+p,w*f),log=ratio_rows(z,w))
    forms={k:{k:1} for k in obj}
    forms.update({'gain'+k:{'E':1,k:-1} for k in TYPES})
    forms.update(extra={'power':1,'cubic':-1},angular={'radial':1,'cubic':-1})
    report=summarize(obj,forms)
    if mala:
        order=np.arange(len(y)).reshape(-1,2,2).transpose(0,2,1).ravel()
        alt=summarize({k:v[order] for k,v in obj.items()},forms)
        for k,s in report['stats'].items():
            s['steps']=alt['stats'][k]['start']
    flags=[]
    for k,s in report['stats'].items():
        s['maxBlockSE']=max(s['blocks'].values())
        s['ESSperScoringSecond']=w.size/(max(1.e-10,seconds)*s['tau'])
        if k in GAIN+['E','cubic']:
            for split in ('start','time','steps'):
                if split in s:
                    delta,se=s[split]
                    if abs(delta)>max(3*se,1.e-7):
                        flags.append([k,split,delta,se])
            if s['lagLimit']:
                flags.append([k,'lagLimit'])
    for k in ('E',*TYPES):
        z=report['weights'][k]
        if z['maxRelative']>100 or z['ESS']<.25 or z['sign']<.2:
            flags.append([k,'weights'])
    report.update(relative=weights,flags=flags)
    return report


def pool(reports):
    out={k:combine([(1/len(reports),r['stats'][k]) for r in reports]) for k in FIELDS}
    for k,s in out.items():
        if all('steps' in r['stats'][k] for r in reports):
            z=np.array([r['stats'][k]['steps'] for r in reports])
            s['steps']=[z[:,0].mean(),np.linalg.norm(z[:,1])/len(z)]
    return out


def flex(p,stage):
    assert p in 'GC' and stage in (5,6,7,8)
    pack=candidate(p,128)
    seen=set()
    for j in pack[3]['jobs']:
        register(j,seen)
    for t in (0,1):
        start=time.monotonic()
        x,y,b,info=load(p,stage,t)
        register(info,seen)
        path=OUTPUT/('change'+info['key']+'.json')
        config=dict(source=info,fit=pack[-1],program=sha(Path(__file__)),
                    kernel=sha(Path('flex24/angular.cpp')),python=sha(Path('flex24/angular.py')))
        if path.exists():
            assert json.loads(path.read_bytes())['cfg']==config
            continue
        z=evaluate(x,pack)
        seconds=time.monotonic()-start
        stats={'E':energy(y,z,seconds,stage in (5,8))}
        if p=='C':
            stats['bounded']=energy(b,z,seconds,stage in (5,8))
        else:
            np.testing.assert_array_equal(y,b)
        output=dict(cfg=config,laws=stats,seconds=time.monotonic()-start,
                   peakKiB=resource.getrusage(0).ru_maxrss)
        compact(path,output)
        print(path,output['seconds'],[r['stats']['gaincubic']['value'] for r in stats.values()],
              flush=True)


def summary():
    seen=set()
    records={}
    for p in 'GC':
        pack=candidate(p,128)
        for j in pack[3]['jobs']:
            register(j,seen)
        for i in range(5,9):
            for t in range(2):
                stem=f'mx{p}128r31A{i}1{t}'
                job=json.loads((OUTPUT/f'change{stem}.json').read_bytes())
                info=job['cfg']['source']
                register(info,seen)
                assert info['key']==stem and job['cfg']['fit']==pack[-1]
                ref=json.loads(Path('motion/data','stats_'+stem+'.json').read_bytes())
                assert ref['motion']['chainIDs']==info['ids']
                for h,b in job['laws'].items():
                    np.testing.assert_allclose(ref['stats'][h]['value'],b['stats']['E']['value'],
                                               rtol=0.,atol=1.e-7)
                records[p,i,t]=job
    pooled={}
    for name,stages in dict(initial=[5],hmc=[6,7],final=[8],all=[5,6,7,8]).items():
        out=pooled[name]={}
        for law in ('E','bounded'):
            def arm(p,tw):
                return [records[p,i,t]['laws'][law if p=='C' else 'E'] for i in stages for t in tw]
            out[law]={}
            for lab,tw in [('both',[0,1]),('10',[0]),('11',[1])]:
                g,c=pool(arm('G',tw)),pool(arm('C',tw))
                gap={k:combine([(1,g[k]),(-1,c[k])]) for k in ('E','cubic','gaincubic','extra')}
                out[law][lab]=dict(G=g,C=c,gap=gap)
            both=out[law]['both']
            print(name,law,'G C gap',[both[p]['gaincubic']['value'] for p in ('G','C','gap')])
    flags={f'{p}{i}1{t}'+h:b['flags'] for (p,i,t),job in records.items()
           for h,b in job['laws'].items() if b['flags']}
    compact(OUTPUT/'angularPool.json',dict(pooled=pooled,flags=flags,
            seconds=sum(j['seconds'] for j in records.values()),
            peakKiB=max(j['peakKiB'] for j in records.values())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task',choices=['G','C','pool'])
    parser.add_argument('--stage',type=int,choices=range(5,9))
    args=parser.parse_args()
    if args.task=='pool':
        summary()
    else:
        for i in ([args.stage] if args.stage else range(5,9)):
            flex(args.task,i)
