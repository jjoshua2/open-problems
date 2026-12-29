# SPDX-License-Identifier: Apache-2.0
"""Compare predictions and the new direct measurements from chain sums."""
import argparse
from itertools import product
import json
from ledger import D,A,digest,read,tally,check,compare,difference
from verify12 import extended,summarize,file,P,B


def checkrun(ns):
    used=set()
    tally([0,1],used)
    for n in (64,128):
        prev=read(file(f'mixed{n}pool01'))
        assert not used.intersection(prev['ids'])
        used.update(prev['ids'])
    out={}
    choice=read(file('windows31'))['selection']
    for n in ns:
        a=read(file(f'target{n}pool'))['panels']
        b=read(file(f'windows32_{n}_01'))['panels']
        y={}
        for d in read(file(f'target{n}smoke')):
            assert d['anchor']<1.e-6 and d['maxPointError']<1.e-6
            assert max(j['kinetic'] for j in d['ordinary'])<.02
        for p,t in product(P,B):
            key=f'target{n}{p}1{t}'
            j=read(file(key))
            c=j['cfg']
            seed=82_000_001+int(n==128)*100+int(p=='C')*10+t*2
            assert (c['n'],c['tw'],c['phase'],c['rs'],c['seed'])==(n,t,p,32,seed)
            assert c['variant']==choice[p]=='s63low' and c['guide']
            assert c['window']==digest('range12/target.py')
            assert c['code']==digest('flex24/innerdirect.py')
            assert c['models']==[digest(f'day/data/mx{p}{n}r32Refit.json'),digest(A/f'wide{p}.json'),
                   digest(A/f'inner{p}.json'),digest(file('windows31')),digest(file(f'windowFit{p}63'))]
            if p=='C':
                assert c['shift']==seed+200000
            for uid in j['motion']['chainIDs']+[seed]+([c['shift']] if p=='C' else []):
                assert uid not in used
                used.add(uid)
            assert j['motion']['minFrequency']>0 and j['point']<1.e-6 and j['info']['reverse']<1.e-6
            y[0,1,p,t]=extended(j)
        compare({k:{h:z for h,z in v.items() if h!='potential'} for k,v in y.items()},a)
        delta={}
        for tag in ('all','10','11'):
            delta[tag]={p:{x:difference(a[tag][p][x]['value'],b[tag][p][u]['value']) for x,u in
                [('E','selected'),('vsMixed','gain'),('vsMixedPrice','gain')]} for p in ['G','C','gap']}
        out[n]=dict(freshMinusPredicted=delta,summary=summarize(y,a['all']))
        print(n,'gap',a['all']['gap']['E']['value'],'minus prediction',delta['all']['gap']['E'])
    return dict(data=out,uniqueIDs=len(used))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--save',action='store_true')
    ap.add_argument('sizes',nargs='*',type=int)
    args=ap.parse_args()
    v=checkrun(args.sizes or [64,128])
    if args.save:
        with file('verifiedTarget').open('x') as f:
            json.dump(v,f,indent=1,allow_nan=False)
            f.write('\n')
    elif not args.sizes:
        assert read(file('verifiedTarget'))==json.loads(json.dumps(v))
