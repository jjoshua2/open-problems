# SPDX-License-Identifier: Apache-2.0
"""Independent reduction from the compact cards, including shared-law loops.

No Monte Carlo banks, JAX, native code or NumPy required. Float64 input.
"""
from pathlib import Path
from statistics import fmean
from math import fsum,sqrt,hypot,isclose
import hashlib
import json
import sys

DATA=Path(__file__).resolve().parent/'data'
def read(key):
    return json.loads((DATA/(key+'.json')).read_text())

def same(a,b):
    assert isclose(a,b,rel_tol=1.e-8,abs_tol=1.e-8),(a,b)

def combine(results):
    return [fmean(x for x,_ in results),hypot(*(s for _,s in results))/len(results)]

def limits(states):
    return [min(states),max(states)]

def law(key):
    s=read(key)
    c=s['cfg']
    assert c['n']==21 and c['rs']==30 and s['key']==key
    assert c['ids'][0]==hashlib.sha256((DATA/(c['phase']+'.npz')).read_bytes()).hexdigest()
    assert c['chains']==len(s['motion']['chainIDs'])==64
    return s

def check_unique(keys):
    ids=[]; seeds=[]
    for key in set(keys):
        x=law(key)
        ids.extend(x['motion']['chainIDs'])
        seeds.append(x['cfg']['seed'])
    assert len(set(ids))==len(ids) and len(set(seeds))==len(seeds)

def paired(card):
    # Combine sums from the two guided laws. If the two matching masses
    # are M_A and M_B, use M_B * A + M_A * B. Any common factor cancels.
    left,right=card['sources']
    a,b=card['chainSums']
    def total(rows):
        return [fsum(col) for col in zip(*rows)]
    n=[law(k) for k in (left,right)]
    for j,(q,block) in enumerate(zip(n,(a,b))):
        assert q['cfg']['ids']==card['ids'][j]
        assert q['bank']==card['banks'][j]
        assert len(block)==q['cfg']['chains']
        for m,x in zip(card['means'][j],total(block)):
            same(m,x/(len(block)*q['cfg']['count']))
    def once(x,y):
        z=[y[0]*u+x[1]*v for u,v in zip(x,y)]
        e=z[4]/z[2]-z[5]/z[3]
        return e-z[12]/sqrt(z[2]*z[3])
    A,B=total(a),total(b)
    def deletions(rows,other,first):
        # Recompute totals directly, omitting the very same chain in
        # every contrast that uses this bank. Row count cancels.
        drop=[total(rows[:i]+rows[i+1:]) for i in range(len(rows))]
        return [once(u,other) if first else once(other,u) for u in drop]
    full=once(A,B)
    return full,{left:deletions(a,B,True),right:deletions(b,A,False)}

def jack(terms):
    # terms are triples (coefficient, full value, bank-keyed deletions)
    value=fsum(c*v for c,v,_ in terms)
    by={}
    for c,v,deletes in terms:
        for name,arr in deletes.items():
            target=by.setdefault(name,[0.]*len(arr))
            assert len(target)==len(arr)
            for i,a in enumerate(arr):
                target[i]+=c*(a-v)
    error=0.
    for x in by.values():
        center=fmean(x)
        error+=(len(x)-1)/len(x)*fsum((a-center)**2 for a in x)
    return [value,sqrt(error)],max(abs(a) for x in by.values() for a in x)

def report(prefix,indices):
    d=[read(prefix+str(i)+'angle') for i in indices]
    assert len(d)==2 and [j['guide'] for j in d]==[[0,0],[1,1]]
    check_unique(sum([j['sources'] for j in d],[]))
    rec=[paired(card) for card in d]
    stats=[c['stats']['signedGain'] for c in d]
    for r,s in zip(rec,stats):
        z,_=jack([(1.,*r)])
        for i in range(2):
            same(z[i],s['value'][i])
    coeff=[(.5,*r) for r in rec]
    s,largest=jack(coeff)
    for i,x in enumerate(combine([t['value'] for t in stats])):
        same(s[i],x)
    b=max(hypot(*(t['blocks'][key] for t in stats))/2 for key in stats[0]['blocks'])
    lag=hypot(*(t['lagSE'] for t in stats))/2
    idx=10 # column signedGain in angle21.NAMES2, after angleGain
    assert list(d[0]['stats'])[idx]=='signedGain'
    times=[sig['ac']['tau'][idx] for card in d for sig in card['signals']]
    tail=[sig['absolute'][-1][idx]**2/(law(key)['cfg']['count']*64*sig['influenceVariance'][idx])
          for card in d for key,sig in zip(card['sources'],card['signals'])]
    fractions=[]
    for card in d:
        n=law(card['sources'][0])['cfg']['count']*64
        assert law(card['sources'][1])['cfg']['count']*64==n
        power=fsum(z['influenceVariance'][idx] for z in card['signals'])
        fractions.append(max(z['absolute'][-1][idx]**2 for z in card['signals'])/(n*power))
    a,c=[t['value'] for t in stats]
    return dict(gain=s,largestDeletion=largest,blockMax=b,lag=lag,individual=[a,c],
            difference=[a[0]-c[0],hypot(a[1],c[1])],
            start=combine([t['start'] for t in stats]),time=combine([t['time'] for t in stats]),
            influenceTau=limits(times),largestPointVarianceShare=max(tail),
            twoLawShare=fractions,
            minESS=min(min(card['ESS']) for card in d),maxRelative=max(max(card['maxRelative']) for card in d),
            sources=[p['sources'] for p in d],
            **{key:combine([p['stats'][key]['value'] for p in d])
               for key in ['overlap','hermiticity','angleGain','netKinetic','netPotential']},raw=combine([p['stats']['gain']['value'] for p in d])),coeff

def main(mode):
    labels={'screen':['roundsrefitbr','roundsstarbr','refitstarbr','refitfinebr','refittogetherbr',
                      'starrestrainedbr','starannularbr','starregularbr'],
            'confirm':['longStar','longControl','longRegular','longAll'],
            'repeat':['repControl','repShort','repReg']}
    contrasts={'screen':{'closure':{'roundsrefitbr':1,'refitstarbr':1,'roundsstarbr':-1},
                        'shortSameWall':{'starregularbr':1,'starrestrainedbr':-1}},
               'confirm':{'closure':{'longStar':1,'longRegular':1,'longAll':-1},
                          'refitToRegular':{'longControl':1,'longRegular':1}},
               'repeat':{'starToRestrained':{'repReg':1,'repShort':-1}}}
    result={}; runs={}
    for tag in labels[mode]:
        result[tag],runs[tag]=report(tag,[2,3] if mode=='confirm' else [0,1])
    keys=sorted(set(k for terms in runs.values() for _,_,d in terms for k in d))
    check_unique(keys)
    for tag,co in contrasts[mode].items():
        terms=[(c*k,f,d) for label,k in co.items() for c,f,d in runs[label]]
        z,m=jack(terms)
        result[tag]=dict(gain=z,largestDeletion=m,linearCombination=co)
    return result

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for stage in sys.argv[1:] or ['screen','confirm','repeat']:
        data=main(stage)
        for k,v in data.items():
            print(k,*(round(t,6) for t in v['gain']),round(v.get('blockMax',-1.),6),v.get('largestPointVarianceShare',''))
        p=DATA/('audit-'+stage+'.json')
        raw=json.dumps(data,indent=1,allow_nan=False)+'\n'
        if p.exists():
            assert p.read_text()==raw
        else:
            with p.open('x') as f:
                f.write(raw)
