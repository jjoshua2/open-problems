# SPDX-License-Identifier: Apache-2.0
"""Reduce compact 33 cards without loading the sampler, coordinates or shared libraries."""
import argparse
from itertools import product
import json
from pathlib import Path
from math import hypot,fsum,sqrt
from ledger import check,reduce,pool,difference,digest,read,D
from stats31 import combine

OUT=Path('dilation33/data')
B=(0,1)
PH='GC'
FILES=('E','T','V','B','Bragg','gain','gainPrice','weak0','weak1','reverse','baseline','price','tail')
HOLD=('E','local','scalar','localGain','scalarGain','extra','localPrice','scalarPrice')

def doc(key):
    return read(OUT/(key+'.json'))

def key(a,n,p,t,i):
    return f'{a}{n}{p}1{t}r{i}'

def unique(used,d):
    c=d['cfg']
    x=d['motion']['chainIDs']+[c['seed']]+([c['shift']] if c['phase']=='C' else [])
    assert len(x)==len(set(x)) and used.isdisjoint(x)
    used.update(x)

def confirm(d,arm,n,p,t,i):
    c=d['cfg']
    seed=93000000+100000*(arm=='local')+1000*i+100*(n==128)+10*(p=='C')+t
    shift=seed+300000 if p=='C' else None
    assert (c['arm'],c['n'],c['tw'],c['phase'],c['rs'],c['rep'],c['seed'],c['shift'])==(arm,n,t,p,33,i,seed,shift)
    assert c['guide']==(i%3!=2) and not c['smoke'] and c['burn']==4096 and c['count']==4096
    assert all(digest(f)==h for f,h in c['source'].items())
    expected=[digest(f'day/data/mx{p}{n}r33Refit.json'),digest(f'flex24/data/wide{p}.json'),
              digest(D/'windows31.json'),digest(D/f'windowFit{p}63.json')]
    if arm=='local':
        expected.append(digest(OUT/f'fit{n}{p}.json'))
    assert expected==c['models']
    assert d['tests'] is None and d['motion']['minFrequency']>0
    assert max(d['point'],d['anchor'],d['info']['reverse'])<1.e-6
    assert len(d['bank'])==64 and len(d['info']['accept'][0])==12
    assert d['info']['checkpoints'][-2]['i']==0
    assert d['key']==key(arm,n,p,t,i)
    return reduce(d)

def deletions(d,k):
    def values(indices):
        y={}
        for f,a in d['forms'][k].items():
            j=d['names'].index(f)
            num,den=[fsum(d['sums'][i][j][u] for i in indices) for u in B]
            assert den>0
            y[f]=a*num/den
        return fsum(y.values())
    v=d['stats'][k]['value'][0]
    keep=list(range(12))
    check(values(keep),v)
    check(values(keep[::2])-values(keep[1::2]),d['stats'][k]['start'][0])
    return [values(keep[:i]+keep[i+1:])-v for i in keep]

def group(stats,fields):
    # Keys are independent job, phase and final twist bit.
    out={}
    for p in ('G','C','gap'):
        m=sum(phase=='G' for i,phase,t in stats)
        assert 2*m==len(stats)
        parts=[((1 if p!='gap' or phase=='G' else -1)/m,d)
               for (i,phase,t),d in stats.items() if p in ('gap',phase)]
        out[p]={k:combine([(a,d[k]) for a,d in parts]) for k in fields}
    return out

def sensitivity(jobs,p,field):
    m=len(jobs)//2
    signs=lambda h:1 if p!='gap' or h=='G' else -1
    ls=[(signs(h),d) for (_,h,_),d in jobs.items() if p in ('gap',h)]
    v=fsum(s*d['stats'][field]['value'][0] for s,d in ls)/m
    change=[s*delta/m for s,d in ls for delta in deletions(d,field)]
    return dict(range=[v+min(change),v+max(change)],maxShift=max(map(abs,change)),
                reversals=sum((v+h)*v<0 for h in change))

def summarize(jobs,fields):
    allkeys=set(jobs)
    reps=sorted(set(i for i,p,t in allkeys))
    assert allkeys==set(product(reps,PH,B))
    subsets={'all':jobs}
    for label,q in [('10',lambda i,t:t==0),('11',lambda i,t:t==1),
                    ('direct',lambda i,t:i%3==2),('guide',lambda i,t:i%3!=2)]:
        z={k:v for k,v in jobs.items() if q(k[0],k[-1])}
        if z and z!=jobs:
            subsets[label]=z
    out={}
    for name,z in subsets.items():
        out[name]=group({k:v['stats'] for k,v in z.items()},fields)
        raw={p:pool([reduce(d) for (_,phase,_),d in z.items() if phase==p]) for p in PH}
        for field in fields:
            for p in ('G','C','gap'):
                ref=raw[p][field] if p!='gap' else difference(raw['G'][field],raw['C'][field])
                obj=out[name][p][field]
                check(ref,obj['value'])
                if field in ('E','gain','gainPrice','localGain','scalarGain','extra','local'):
                    obj['delete']=sensitivity(z,p,field)
    return out

def quality(jobs):
    def span(x):
        a=list(x)
        return [min(a),max(a)]
    out={}
    lst=list(jobs.values())
    out['flags']={d['key']:d['flags'] for d in lst if d['flags']}
    for k in ('E','B','gain','gainPrice'):
        if k not in lst[0]['stats']:
            continue
        out[k]={h:span(d['stats'][k][h] for d in lst) for h in ('tau','influenceVariance','ESSperSecond')}
    for k in ('E','baseline','local','scalar'):
        if k in lst[0]['weights']:
            a=[d['weights'][k] for d in lst]
            out[k+'Weights']={u:span(d[u] for d in a) for u in ('ESS','maxRelative','sign')}
    if 'info' in lst[0]:
        for label,h in [('hmc',0),('plain',1)]:
            out[label]=span(x for d in lst for x in d['info']['accept'][h])
        out['motion']=span(d['motion']['minFrequency'] for d in lst)
        out['maxHold']=max(max(d['motion']['longestHolds']) for d in lst)
        out['peakInfluence']={k:max(d['influence'][k]['squareShare'] for d in lst) for k in ('E','gain','B')}
    out['seconds']=sum(d['seconds'] for d in lst)
    out['peakKiB']=max(d['peakKiB'] for d in lst)
    return out

def bridge(n):
    records={(0,p,t):doc(f'dilate{n}{p}1{t}') for p,t in product(PH,B)}
    for (_,p,t),d in records.items():
        prov=d['meta']
        assert prov['script']==digest('dilation33/dilate.py')
        assert prov['refs']==[digest(f'{s}/{k}.json') for s,k in zip((D,OUT),prov['origins'])]
        check(d['base']['stats']['ownB']['value'],doc(key('carry',n,p,t,0))['stats']['E']['value'])
    base=group({k:v['base']['stats'] for k,v in records.items()},('ownA','ownB','ownGain','gain','pairedMinusOwn'))
    forecast=read(D/'forecast.json')[str(n)]['Selected']
    for p in ('G','C','gap'):
        check(base[p]['ownA']['value'],forecast[p]['33'])
    extra=group({k:v['stats'] for k,v in records.items()},('overlap','controlled','null','raw'))
    return dict(base=base,mixed=extra,flags={d['meta']['origins'][0]:d['base']['flags'] for d in records.values()})

def structure(n,reps):
    A={}
    for i,p,t in product(reps,PH,B):
        name=key('local',n,p,t,i)
        d=doc('order'+name)
        assert d['key']==name and digest(OUT/(name+'.json'))==d['meta']['reference']
        assert all(digest(f)==v for f,v in d['meta']['code'].items())
        A[i,p,t]=d
    out={}
    for variant in ('local','carry','change'):
        rows={}
        for p in PH:
            rows[p]=pool([a['stats'][variant] for (i,h,t),a in A.items() if p==h])
        rows['gap']={k:difference(rows['G'][k],rows['C'][k]) for k in rows['G']}
        out[variant]=rows
    out['free']={str(10+t):A[reps[0],'G',t]['free'] for t in B}
    return out

def run(n,used,opt):
    forecast=read(D/'forecast.json')[str(n)]['Selected']
    out=dict(frozen={p:forecast[p]['33'] for p in ('G','C','gap')})
    for p,t in product(PH,B):
        unique(used,read(D/f'target{n}{p}1{t}.json'))
    for arm,reps in [('carry',(0,1,2)),('local',opt.local)]:
        assert len(reps)==len(set(reps))
        jobs={}
        for i,p,t in product(reps,PH,B):
            d=doc(key(arm,n,p,t,i))
            unique(used,d)
            confirm(d,arm,n,p,t,i)
            jobs[i,p,t]=d
        panels=summarize(jobs,FILES)
        obj=panels['all']
        out[arm]=dict(panels=panels,quality=quality(jobs),
            minusFrozen={p:difference(row['E']['value'],out['frozen'][p]) for p,row in obj.items()})
        z=obj['gap']['E']
        print(n,arm,*(obj[k]['E']['value'] for k in ('G','C','gap')),z['maxBlockSE'],z['delete'])
    hold={(2,p,t):doc('test'+key('carry',n,p,t,2)) for p,t in product(PH,B)}
    for (_,p,t),v in hold.items():
        assert v['meta']==dict(reference=digest(OUT/(v['key']+'.json')),model=digest(OUT/f'fit{n}{p}.json'),
                               code=digest('dilation33/holdout.py'))
        check(v['stats']['E']['value'],doc(v['key'])['stats']['E']['value'])
    out['holdout']=dict(panels=summarize(hold,HOLD),quality=quality(hold))
    test=out['holdout']['panels']['all']
    out['checks']={}
    for p in ('G','C','gap'):
        local=out['local']['panels']['all'][p]
        # Only carry 2 gives an untouched forward prediction. Fitted updates held fixed.
        out['checks'][p]=dict(directMinusPrediction=difference(local['E']['value'],test[p]['local']['value']),
                    reverseMinusForward=difference(local['gainPrice']['value'],test[p]['localGain']['value']))
        print(n,p,'local gain forecast',test[p]['localGain']['value'],'independent reverse',local['gainPrice']['value'])
    if opt.bridge:
        out['bridge']=bridge(n)
    if opt.order:
        out['order']=structure(n,opt.order)
    return out

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--local',type=int,nargs='+',required=True)
    ap.add_argument('--bridge',action='store_true')
    ap.add_argument('--order',type=int,nargs='+')
    ap.add_argument('--write',action='store_true')
    ap.add_argument('--output',type=Path,default=OUT/'study.json')
    args=ap.parse_args()
    used=set()
    a={str(n):run(n,used,args) for n in (64,128)}
    a.update(ids=len(used),local=args.local,order=args.order)
    file=args.output
    if args.write:
        with file.open('x') as f:
            json.dump(a,f,allow_nan=False,separators=(',',':'))
            f.write('\n')
    elif file.exists():
        assert json.loads(json.dumps(a))==read(file)
