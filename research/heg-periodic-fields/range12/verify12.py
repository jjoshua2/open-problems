# SPDX-License-Identifier: Apache-2.0
"""Independent reduction of compact records. Requires only Python's stdlib."""
from itertools import product
from pathlib import Path
from math import hypot
from argparse import ArgumentParser
import json

from ledger import D,A,read,digest,reduce,check,difference,pool,compare,tally,B,P


def file(k):
    return D/(k+'.json')


def extended(d):
    j={**d,'forms':dict(**d['forms'],potential=dict(E=1,T=-1))}
    j['stats']={**d['stats'],'potential':{'value':[0,0]}}
    # Derive the V error from common deletions rather than assuming independent T and E.
    i=d['names'].index('E')
    t=d['names'].index('T')
    def val(u):
        assert all(s[i][1]==s[t][1] for s in u)
        return sum(s[i][0]-s[t][0] for s in u)/sum(s[i][1] for s in u)
    s=d['sums']
    v=[val(s[:l]+s[l+1:]) for l in range(12)]
    ave=sum(v)/len(v)
    j['stats']['potential']['value']=[val(s),((11/12)*sum((r-ave)**2 for r in v))**.5]
    return reduce(j)


def summarize(arms,saved):
    u={}
    for p in P:
        vals=pool([v for (i,g,q,t),v in arms.items() if q==p])
        u[p]={k:vals[k] for k in ('E','T','potential','B')}
        check(u[p]['E'],saved[p]['E']['value'])
        check(u[p]['T'][0]+u[p]['potential'][0],u[p]['E'][0])
    u['gap']={k:difference(v,u['C'][k]) for k,v in u['G'].items()}
    return u


def trial(d):
    # Verify the archived RMS and energy sign at the largest influence point.
    for p in P:
        k=d['results'][p]
        src=A if k['key'].startswith('newInner') else D
        f=src/(k['key']+'.json')
        assert digest(f)==k['source']
        check(abs(k['influence']),read(f)['stats']['E']['influenceQuantiles'][-1])
        assert len(k['tests'])==2 and max(abs(w['impact']) for w in k['tests'])<1.e-5
    for key,j in d['condition'].items():
        assert digest(file(key))==j['source']
        reduce(j)


def validate(reps):
    tag=''.join(map(str,reps))
    seen=set()
    core=tally([0,1],seen)
    assert read(file('ledger01'))==json.loads(json.dumps(core))
    assert digest('range12/ritz.py')==read(file('ritzFit'))['script']
    assert digest('range12/logmix.py')==read(file('logFit'))['script']
    output={}
    for n in [64,128]:
        x=read(file('direct01'))['data'][str(n)]
        m=read(file(f'mixed{n}pool{tag}'))
        for v,r in [('inner','01'),('mixed',tag)]:
            s=read(file(f'points{v}{n}_{r}'))
            assert s['script']==digest('range12/endpoints.py')
            trial(s)
        for v in read(file(f'mixed{n}smoke')):
            assert max(t['kinetic'] for t in v['stencil'])<.02
        fresh={}
        inner={}
        mixes={k:{} for k in ['log','ritz','order']}
        for i,g,p,t in product(B,B,P,B):
            seed=70_000_000+i*1000+int(n==128)*100+int(p=='C')*10+2*t+g
            key=f'newInner{seed}'
            idx=i,g,p,t
            inner[idx]=extended(read(A/f'{key}.json'))
            for kind in mixes:
                j=read(file(kind+key))
                assert j['key']==key
                if kind=='order':
                    assert j['stamp']['code']==digest('range12/order12.py')
                elif kind=='log':
                    assert j['stamp']['fit']==digest(file('logFit'))
                else:
                    assert j['fit']==digest(file('ritzFit'))
                mixes[kind][idx]=reduce(j,256 if kind=='order' else 4096)
        for kind,v in mixes.items():
            if kind=='order':
                o=read(file('order01'))[str(n)]['panels']['all']
                for p in P:
                    arm=pool([z for key,z in v.items() if key[2]==p])
                    for k,s in arm.items():
                        check(s,o[p][k]['value'])
            else:
                compare(v,read(file(kind+'32_01'))[str(n)]['panels'])
        for i,p,t in product(reps,P,B):
            j=read(file(f'mixed{n}{p}r{i}1{t}'))
            cfg=j['cfg']
            seed=75_000_001+i*1000+int(n==128)*100+int(p=='C')*10+2*t
            assert cfg['seed']==seed and cfg['guide'] and cfg['fresh']==digest('range12/confirm12.py')
            assert cfg['models'][-1]==digest(file('fit'+p))
            assert cfg['burn']==cfg['count']==4096 and cfg['rs']==32
            if p=='C':
                assert cfg['shift']==seed+200000
            for x1 in j['motion']['chainIDs']+[seed]+([cfg['shift']] if p=='C' else []):
                assert x1 not in seen
                seen.add(x1)
            fresh[i,1,p,t]=extended(j)
        compare({k:{field:z for field,z in v.items() if field!='potential'}
                        for k,v in fresh.items()},m['panels'])
        output[n]=dict(inner=summarize(inner,x['panels']['all']),mixed=summarize(fresh,m['panels']['all']),
                       draws=dict(inner=len(inner)*49152,mixed=len(fresh)*49152))
        print('N',n,'fresh Mixed E, T, V, B gaps',output[n]['mixed']['gap'])
    for which in ['inner','mixed']:
        output[which+'Size']={k:difference(x,output[64][which]['gap'][k])
                        for k,x in output[128][which]['gap'].items()}
    return dict(data=output,uniqueIDs=len(seen))


def windows(reps):
    tag=''.join(map(str,reps))
    train=read(file('windows31'))
    frozen=train['selection']
    opt=[f's{s}{k}' for s,k in product([54,63,72,84],['low','base'])]
    for p in P:
        assert min(opt,key=lambda x:train['panels']['all'][p][x]['value'][0])==frozen[p]
        for s in [54,63,72,84]:
            z=read(file(f'windowFit{p}{s}'))
            assert z['source']==digest(file('fit'+p)) and z['script']==digest('range12/windowfit.py')
    for rs,n in [(31,128),(32,64),(32,128)]:
        z=train if rs==31 else read(file(f'windows32_{n}_{tag}'))
        assert z['script']==digest('range12/windows.py') and z['selection']==frozen
        if rs==32:
            assert z['prior']==digest(file('windows31'))
        jobs={}
        for p,i,t in product(P,range(3) if rs==31 else reps,B):
            k=f'wide{p}{3+i}1{t}' if rs==31 else f'mixed{n}{p}r{i}1{t}'
            j=read(file('win'+k))
            assert j['cfg']['source']==digest(file('contrast'+k if rs==31 else k))
            for s,h in j['cfg']['fits'].items():
                assert h==digest(file('windowFit'+p+s))
            result=reduce(j)
            if rs==32:
                check(result['selected'],result[frozen[p]])
            jobs[p,i,t]=result
        for tag0 in ['all','10','11']:
            arms={}
            for p in P:
                arms[p]=pool([v for (q,i,t),v in jobs.items() if p==q and tag0 in ('all',str(10+t))])
            arms['gap']={k:difference(arms['G'][k],arms['C'][k]) for k in set(arms['G'])&set(arms['C'])}
            for p,row in z['panels'][tag0].items():
                for k,v in row.items():
                    check(arms[p][k],v['value'])
    print('Verified selection, ordinary and paired errors from the range sweep',frozen)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--save',action='store_true')
    ap.add_argument('--reps',type=int,nargs='+',default=[0,1])
    opt=ap.parse_args()
    out=validate(opt.reps)
    windows(opt.reps)
    target=file('verified')
    if opt.save:
        with target.open('x') as f:
            json.dump(out,f,indent=1,allow_nan=False)
            f.write('\n')
    else:
        assert read(target)==json.loads(json.dumps(out))
    print('OK. Checked identities',out['uniqueIDs'])
