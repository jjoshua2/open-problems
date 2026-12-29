# SPDX-License-Identifier: Apache-2.0
"""Recompute every chain error and contrast without banks, evaluators or NumPy."""
from hashlib import sha256
from itertools import product
from math import fsum,hypot,isclose,sqrt
from pathlib import Path
import argparse
import json

D=Path('range12/data')
A=Path('flex24/data')
B=(0,1)
P='GC'


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def check(x,y,tol=1.e-7):
    if isinstance(x,(list,tuple)):
        for a,b in zip(x,y,strict=True):
            check(a,b,tol)
    else:
        assert isclose(x,y,abs_tol=tol,rel_tol=1.e-12),(x,y)


def reduce(j,count=4096):
    # Direct summation over surviving chains (no subtraction from totals).
    m=j['chains']
    assert m==len(j['sums'])==12 and j['count']==count
    out={}
    def deleted(indices):
        r={}
        for l,k in enumerate(j['names']):
            num,den=[fsum(j['sums'][i][l][h] for i in indices) for h in B]
            assert den>0
            r[k]=num/den
        return {k:fsum(a*r[x] for x,a in term.items()) for k,term in j['forms'].items()}
    ids=list(range(m))
    a=deleted(ids)
    loo=[deleted(ids[:i]+ids[i+1:]) for i in ids]
    assert set(a)==set(j['stats'])
    for k,v in a.items():
        avg=fsum(u[k] for u in loo)/m
        se=sqrt((1-1/m)*fsum((u[k]-avg)**2 for u in loo))
        check((v,se),j['stats'][k]['value'])
        out[k]=(v,se)
    return out


def pool(rows):
    return {k:(fsum(r[k][0] for r in rows)/len(rows),hypot(*(r[k][1] for r in rows))/len(rows))
            for k in rows[0]}


def difference(x,y):
    return x[0]-y[0],hypot(x[1],y[1])


def compare(streams,saved):
    for k in ('all','10','11','direct','guide','rep0','rep1','r0g0','r0g1','r1g0','r1g1','mala'):
        if k not in saved:
            continue
        G,C=[pool([d for (i,g,q,t),d in streams.items() if q==p and
               k in ('all',str(10+t),['direct','guide','mala'][g],f'rep{i}',f'r{i}g{g}')]) for p in P]
        report={'G':G,'C':C,'gap':{j:difference(G[j],C[j]) for j in G}}
        for arm,ests in report.items():
            for name,z in ests.items():
                check(z,saved[k][arm][name]['value'])
    return len(streams)


def fit():
    for p in P:
        j=read(D/f'fit{p}.json')
        for f,h in j['cfg']['files'].items():
            assert digest(f)==h
        assert digest(A/f'inner{p}.json')==j['cfg']['prior']
        for f in j['cfg']['jobs']:
            assert digest(A/(f['key']+'.json'))==f['sha256']
        x=j['fits']
        assert [x[k]['count'] for k in ['same','short','joint','mixed']]==[597,597,1194,len(j['labels'])]
        old=read(A/f'inner{p}.json')['fit']
        check(x['short']['w'][597:1194],old['w'])
        check(x['short']['offset'],old['offset'])
        assert not any(x['same']['w'][597:]+x['short']['w'][:597]+x['short']['w'][1194:]+x['joint']['w'][1194:])


def tally(reps,seen=None):
    tag=''.join(map(str,reps))
    d=read(D/f'direct{tag}.json')
    for f,h in d['files'].items():
        assert digest(f)==h,f
    if seen is None:
        seen=set()
    def add(item):
        assert item not in seen,item
        seen.add(item)
    for p,t,i in product(P,B,range(6)):
        for pref in ['wide','rs32']:
            j=read(A/f'{pref}{p}{i}1{t}.json')
            assert (j['cfg']['phase'],j['cfg']['tw'],j['cfg']['rep'])==(p,t,i)
            for x in j['motion']['chainIDs']+[j['cfg']['seed']]+([j['cfg']['shift']] if p=='C' else []):
                add(x)
    for n,p,t,i in product([64,128],P,B,B):
        j=read(A/f'umx{p}{n}r32R{i}1{t}.json')['source']
        for x in j['ids']+j['streams']:
            add(x)
    def observe(k,p):
        j=read(D/f'contrast{k}.json')
        s=j['stamp']
        assert s['sha256']==digest(A/f'{k}.json') and s['key']==k
        assert digest(D/f'fit{p}.json')==s['fit'] and digest('range12/contrast.py')==s['program']
        return reduce(j)
    fit()
    refs={(0,i,p,t):observe(f'wide{p}{3+i}1{t}',p) for i,p,t in product(range(3),P,B)}
    compare(refs,read(D/'contrasts31_.json')['128']['panels'])
    data={}
    for n in [64,128]:
        full={}
        paired={}
        for i,g,p,t in product(reps,B,P,B):
            seed=70_000_000+i*1000+int(n==128)*100+int(p=='C')*10+2*t+g
            k=f'newInner{seed}'
            j=read(A/f'{k}.json')
            cfg=j['cfg']
            assert (cfg['n'],cfg['rs'],cfg['phase'],cfg['tw'],cfg['guide'],cfg['seed'])==(n,32,p,t,g,seed)
            assert cfg['models']==[digest(Path('day/data')/f'mx{p}{n}r32Refit.json'),
                                   digest(A/f'wide{p}.json'),digest(A/f'inner{p}.json')]
            assert cfg['code']==digest('flex24/innerdirect.py')
            add(seed)
            if p=='C':
                assert cfg['shift']==seed+200000
                add(cfg['shift'])
            for x in j['motion']['chainIDs']:
                add(x)
            a=read(D/f'audit{k}.json')
            assert a['source']==digest(A/f'{k}.json') and a['script']==digest('range12/inspect12.py')
            u=full[i,g,p,t]=reduce(a)
            v=paired[i,g,p,t]=observe(k,p)
            for f,z in reduce(j).items():
                check(z,u['weak0' if f=='check' else f])
            check(v['short'],u['priceForm'])
            check(v['gainShort'],u['gainPrice'])
        primary=d['data'][str(n)]['panels']
        compare(full,primary)
        score=read(D/f'contrasts32_{tag}.json')[str(n)]['panels']
        compare(paired,score)
        older={'Refit':read(A/f'innerGrid{n}.json')}
        if n==128:
            older['Wide']=read(A/'innerPool.json')['32_all']
        checks={}
        for origin,row in older.items():
            checks[origin]={}
            for key,tag0 in [('all','both'),('10','10'),('11','11')]:
                checks[origin][key]={p:{x:difference(primary[key][p][x]['value'],row[tag0][p][y]['value'])
                     for x,y in [('E','Inner'),('gain','gain'),('Wide','Wide')]} for p in ['G','C','gap']}
        data[n]=dict(jobs=len(full),freshMinusPrevious=checks)
    assert d['uniqueIDs']==len(seen)
    return dict(data=data,ids=len(seen),previousJobs=len(refs))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--save',action='store_true')
    ap.add_argument('reps',type=int,nargs='+')
    args=ap.parse_args()
    result=tally(args.reps)
    target=D/('ledger'+''.join(map(str,args.reps))+'.json')
    if args.save:
        with target.open('x') as f:
            json.dump(result,f,allow_nan=False,indent=1)
            f.write('\n')
    else:
        assert read(target)==json.loads(json.dumps(result))
    print('Verified all job and pooled chain estimates, digests and identities.',result['ids'])
