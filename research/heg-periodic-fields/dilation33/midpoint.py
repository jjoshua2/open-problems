# SPDX-License-Identifier: Apache-2.0
"""Post-study midpoint decomposition on the already specified three amplitudes."""
import argparse
from itertools import product
import json
from math import sqrt,hypot,fsum
from pathlib import Path

D=Path('dilation33/data')
AMPLITUDES=('local','other','shared')
SOURCE=('carry','local')

def reader(name):
    return json.loads((D/(name+'.json')).read_bytes())

def check(x,y):
    assert abs(x-y)<1.e-7,(x,y)

def midpoint(d):
    # Compute endpoint mean minus midpoint by summing each chain's
    # signed numerator and denominator, including under every deletion.
    def contrast(skip=None):
        def f(k):
            j=d['names'].index(k)
            a,b=[fsum(t[j][u] for l,t in enumerate(d['sums']) if l!=skip) for u in (0,1)]
            assert b>0.
            return a/b
        def total(suffix):
            x,y,z=[f(k+suffix) for k in AMPLITUDES]
            return .5*(x+y)-z
        J=total('')
        P=total('Price')
        return dict(J=J,price=P,tilt=J-P)
    value=contrast()
    loo=[contrast(i) for i in range(12)]
    r={}
    for k,x in value.items():
        avg=fsum(y[k] for y in loo)/12
        se=sqrt(11/12*fsum((y[k]-avg)**2 for y in loo))
        r[k]=dict(value=[x,se],delta=[y[k]-x for y in loo])
    # For A=E_local-E_shared, B=E_other-E_shared we have A-B=transfer.
    # Recover the correlated variance of (A+B)/2 for every block width.
    a,b,c=[d['stats'][k] for k in ('sharing','overOther','transfer')]
    def se(f):
        v=.5*(f(a)**2+f(b)**2)-.25*f(c)**2
        assert v>=-1.e-13
        return sqrt(max(0.,v))
    check(.5*(a['value'][0]+b['value'][0]),r['J']['value'][0])
    check(se(lambda x:x['value'][1]),r['J']['value'][1])
    r['J']['blocks']={w:se(lambda x:x['blocks'][w]) for w in a['blocks']}
    for split in ('start','time'):
        r['J'][split]=[.5*(a[split][0]+b[split][0]),se(lambda x:x[split][1])]
    return r

def pool(jobs):
    assert len(jobs)==2
    def pair(a,b):
        return [.5*(a[0]+b[0]),.5*hypot(a[1],b[1])]
    out={}
    for k in ('J','price','tilt'):
        a,b=[d[k] for d in jobs]
        r=out[k]={'value':pair(a['value'],b['value'])}
        shifts=a['delta']+b['delta']
        r['deletion']=[r['value'][0]+.5*f(shifts) for f in (min,max)]
        if k=='J':
            for h in ('start','time'):
                r[h]=pair(a[h],b[h])
            r['blocks']={w:.5*hypot(a['blocks'][w],b['blocks'][w]) for w in a['blocks']}
            r['maxBlockSE']=max(r['blocks'].values())
    return out

def diagnostic(cards):
    w=[d['weights'][k] for d in cards for k in AMPLITUDES]
    stat=[d['stats'][k] for d in cards for k in ('transfer','sharing','overOther','sharedGain','otherGain')]
    def span(v):
        return [min(v),max(v)]
    return dict(weights={k:span([q[k] for q in w]) for k in ('maxRelative','ESS','sign')},
                maxNormalized=max(q['maxRelative'] for q in w)/(12*4096),
                rhat=span([v['rhat'] for d in cards for v in d['ratio'].values()]),
                maxInfluence=max(v['squareShare'] for d in cards for v in d['influence'].values()),
                maxError=max(max(d['checks'][-1]) for d in cards),
                stats={k:span([q[k] for q in stat]) for k in ('tau','ESSperSecond','influenceVariance')},
                flags={d['key']:d['flags'] for d in cards if d['flags']})

def run():
    study=reader('shared')
    result={}
    for s in SOURCE:
        cards=[]
        allrows=result[s]={}
        for n,p in product(('64','128'),'GC'):
            rows=[reader(f'share{s}{n}{p}1{t}') for t in (0,1)]
            cards.extend(rows)
            obj=pool([midpoint(d) for d in rows])
            control=study[n][s]['all'][p]
            check(obj['J']['value'][0],control['sharing']['value'][0]-.5*control['transfer']['value'][0])
            allrows[n+p]=obj
            print(s,n,p,*(obj[k]['value'] for k in ('J','price','tilt')))
        allrows['diagnostic']=diagnostic(cards)
    return result

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',action='store_true')
    a=ap.parse_args()
    d=run()
    if a.save:
        with (D/'midpoint.json').open('x') as f:
            json.dump(d,f,allow_nan=False,separators=(',',':'))
            f.write('\n')
    else:
        assert reader('midpoint')==d
