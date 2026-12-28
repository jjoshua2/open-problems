# SPDX-License-Identifier: Apache-2.0
"""Bank-free independent recomputation of Wide energy ratios from the chain sums."""
import argparse
import hashlib
import json
import math
from pathlib import Path

ROOT=Path('flex24/data')
NAMES=('direct','guide','mala')


def read(file):
    return json.loads(Path(file).read_bytes())


def digest(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def compare(a,b):
    assert len(a)==len(b) and max(abs(x-y) for x,y in zip(a,b))<1.e-7,(a,b)


def rebuild(job,rs):
    m=12
    assert job['count']==4096 and job['chains']==len(job['sums'])==m
    orig='flex' if rs==31 else 'refit'
    fields=['E','T','B','priceForm','priceFull','logFull','Bragg',orig,'parent','pinB','hard','parentTail']
    assert job['names']==fields
    def estimates(omit):
        out={}
        for j,k in enumerate(fields):
            a,b=[math.fsum(v[j][h] for i,v in enumerate(job['sums']) if i!=omit) for h in (0,1)]
            assert b>0
            out[k]=a/b
        out['gain']=out['parent']-out['E']
        out['gainPrice']=out['parent']-out['priceForm']
        out['vs'+orig.capitalize()]=out[orig]-out['E']
        out['vs'+orig.capitalize()+'Price']=out[orig]-out['priceForm']
        out['check']=out['E']-out['priceForm']
        return out
    full=estimates(None)
    leave=[estimates(i) for i in range(m)]
    r={}
    for k,v in full.items():
        bar=math.fsum(t[k] for t in leave)/m
        se=math.sqrt((m-1)/m*math.fsum((t[k]-bar)**2 for t in leave))
        compare([v,se],job['stats'][k]['value'])
        r[k]=v,se,max(job['stats'][k]['blocks'].values())
    return r


def verify(rs,seen):
    pre='wide' if rs==31 else 'rs32'
    start=(65 if rs==31 else 66)*1000000
    records={}
    for p in 'GC':
        base=read(ROOT/f'wide{p}.json')
        assert base['phase']==p and base['model']==digest(f'day/data/mx{p}flex.json')
        assert (base['n'],base['rs'],base['wide']['count'])==(128,31,597)
        for i in range(6):
            for t in (0,1):
                k=f'{pre}{p}{i}1{t}'
                job=read(ROOT/(k+'.json'))
                c=job['cfg']
                assert (c['phase'],c['n'],c['rs'],c['tw'],c['rep'])==(p,128,rs,t,i)
                assert (c['count'],c['burn'],c['chains'])==(4096,4096,12)
                assert c['method']==NAMES[i%3] and c['guide']==(i%3==1)
                assert c['fit']['wide']==digest(ROOT/f'wide{p}.json')
                assert c['fit']['full']==digest(ROOT/f'angular{p}.json')
                assert c['fit']['code']==digest('flex24/wide.py')
                if rs==32:
                    assert c['original']==digest(f'day/data/mx{p}128r32Refit.json')
                for path,h in c['code'].items():
                    assert digest(path)==h,path
                seed=start+100*i+10*(p=='C')+t
                assert c['seed']==seed and c['shift']==(seed+10000 if p=='C' else None)
                ids=job['motion']['chainIDs']
                keys=ids+[seed]+([c['shift']] if p=='C' else [])
                assert len(ids)==12 and len(set(keys))==len(keys) and seen.isdisjoint(keys)
                seen.update(keys)
                assert max(job['checks'].values())<1.e-6
                records[p,i,t]=(job,rebuild(job,rs))
    def result(ii,tt,target,k):
        a=[(1 if p=='G' or target=='C' else -1,records[p,i,t][1][k])
            for p in ('GC' if target=='gap' else target) for i in ii for t in tt]
        scale=len(ii)*len(tt)
        return [math.fsum(s*r[0] for s,r in a)/scale,math.sqrt(math.fsum(r[1]**2 for _,r in a))/scale]
    comparisons={}
    for labels in ('012','345','012345'):
        r=read(ROOT/f'{pre}Pool{labels}.json')['pooled']
        ii=list(map(int,labels))
        for tag,z in r.items():
            ids=ii if tag=='all' else [i for i in ii if tag in (str(i),NAMES[i%3])]
            for name,tt in [('both',[0,1]),('10',[0]),('11',[1])]:
                for target in ('G','C','gap'):
                    for k in records['G',0,0][1]:
                        compare(result(ids,tt,target,k),z[name][target][k]['value'])
        comparisons[labels]={key:{f:result(ii,[0,1],key,f) for f in ('E','gain','gainPrice','priceForm','check')}
                             for key in ('G','C','gap')}
    paths=[j for j,_ in records.values()]
    def span(x):
        return [min(x),max(x)]
    diag=dict(chains=12*len(paths),draws=4096*12*len(paths),
              minFrequency=min(j['motion']['minFrequency'] for j in paths),
              maxHolding=max(max(j['motion']['longestHolds']) for j in paths),
              minSign=min(j['weights']['E']['sign'] for j in paths),
              minESS=min(j['weights']['E']['ESS'] for j in paths),
              maxRelative=max(j['weights']['E']['maxRelative'] for j in paths),
              tau=span([j['stats']['E']['tau'] for j in paths]),
              ESSperSecond=span([j['stats']['E']['ESSperSecond'] for j in paths]),
              variance=span([j['stats']['E']['influenceVariance'] for j in paths]),
              maxPointError=max(max(j['checks'].values()) for j in paths),
              worstGain=min(z['gain'][0]/max(z['gain'][1:]) for _,z in records.values()),
              seconds=sum(j['seconds'] for j in paths),peakKiB=max(j['peakKiB'] for j in paths))
    print(rs,comparisons['012345']['gap']['E'],diag)
    return dict(rebuilt=comparisons,sourceDiagnostics=diag)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--save',type=Path)
    cli.add_argument('--only31',action='store_true')
    args=cli.parse_args()
    ids=set()
    for p in 'GC':
        for j in read(ROOT/f'wide{p}.json')['jobs']:
            ids.update(j['ids']+j['streams'])
        for i in range(5,9):
            for t in (0,1):
                j=read(ROOT/f'wmx{p}128r31A{i}1{t}.json')['source']
                ids.update(j['ids']+j['streams'])
    result={r:verify(r,ids) for r in ([31] if args.only31 else [31,32])}
    if args.save:
        with args.save.open('x') as f:
            json.dump(result,f,indent=1,allow_nan=False)
            f.write('\n')
