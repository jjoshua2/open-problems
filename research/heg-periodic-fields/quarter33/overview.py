# SPDX-License-Identifier: Apache-2.0
"""Check final radius-33 tables independently using only chain numerator/denominator pairs."""
import json
from math import fsum,sqrt,hypot
from pathlib import Path
import sys

ROOT=Path('quarter33')
SEEN=set()
BANKS=set()
SOURCES={}


def read(f):
    return json.loads(Path(f).read_bytes())


def same(a,b):
    assert len(a)==len(b) and max(abs(u-v) for u,v in zip(a,b))<3.e-7,(a,b)


def direct(card):
    c=card['cfg']
    assert c['rs']==33 and c['chains']==8 and card['count']==c['count']
    ids=card['motion']['chainIDs']+[c['seed']]
    if c['shift'] is not None:
        ids.append(c['shift'])
    assert len(set(ids))==len(ids) and SEEN.isdisjoint(ids)
    SEEN.update(ids)
    assert card['bank'] not in BANKS
    BANKS.add(card['bank'])
    n=card['names']
    data=card['sums']
    def one(skip):
        def ratio(k):
            i=n.index(k)
            num,den=zip(*(z[i] for j,z in enumerate(data) if skip!=j))
            assert fsum(den)>0
            return fsum(num)/fsum(den)
        e=ratio('E')
        return dict(E=e,B=ratio('B'),Bragg=ratio('Bragg'),gain=ratio('baseline')-e,
                    gainPrice=ratio('baseline')-ratio('priceForm'))
    m=one(None)
    leaves=list(map(one,range(8)))
    result={}
    for k,v in m.items():
        mean=fsum(a[k] for a in leaves)/8
        se=sqrt(7/8*fsum((a[k]-mean)**2 for a in leaves))
        same([v,se],card['stats'][k]['value'])
        result[k]=[v,se]
    return result


def verify(label,folders,target,partial=False):
    data=[]
    count=0
    for folder in folders:
        p=Path(folder)
        rows={}
        for file in sorted(p.glob('*.json')):
            d=read(file)
            if 'cfg' not in d or d['cfg']['smoke']:
                continue
            c=d['cfg']
            assert c['n']==(64 if p.parent.name=='map64' else 128)
            key=(c['phase'],c['tw'])
            assert key not in rows
            rows[key]=direct(d)
            count+=8*c['count']
            SOURCES[str(file)]=dict(samples=8*c['count'],seed=c['seed'],shift=c['shift'],
                index=label,sha=d['bank'],models=c['models'])
        assert len(rows)==(1 if partial else 4)
        data.append(rows)
    keys={'C11':target} if partial else {k:target[k] for k in
        ['G10','G11','Gboth','C10','C11','Cboth','gap10','gap11','gapboth']}
    out={}
    for key,panel in keys.items():
        phases='GC' if key.startswith('gap') else key[0]
        twists=[0,1] if key.endswith('both') else [int(key[-1])]
        denom=len(data)*len(twists)
        out[key]={}
        for k in ('E','B','Bragg','gain','gainPrice'):
            vals=[(1 if x=='G' or phases=='C' else -1,*u[x,t][k]) for x in phases for u in data for t in twists]
            q=[fsum(s*v for s,v,_ in vals)/denom,hypot(*(err for _,_,err in vals))/denom]
            same(q,panel['mean'][k][:2])
            out[key][k]=q
    print(label,count,out['C11' if partial else 'gapboth']['E'])
    return dict(samples=count,direct=out)


def main():
    a={}
    for label,file,n in [('matched33','three',3),('long33','long',2),('response33','direct',2),
                         ('shape33','direct',2)]:
        a[label]=verify(label,[f'{label}/batch{i+1}' for i in range(n)],
                        read(f'{label}/{file}.json')['results'])
    z=read('pulse33/pulse.json')
    a['pulse33']=verify('pulse33',['pulse33/fresh'],z['fresh'])
    for key,d in a['pulse33']['direct'].items():
        for k,(v1,s1) in d.items():
            v0,s0=a['shape33']['direct'][key][k]
            same([(v0+v1)/2,hypot(s0,s1)/2],z['combined'][key]['mean'][k][:2])
    for j,label in enumerate(['transfer','local']):
        a[label]=verify(label,[f'map64/batch{i+j}' for i in [1,3]],read('map64/results4.json')['direct'][label])
    a['C11']=verify('C11',['quarter33/batch1','quarter33/batch2'],read(ROOT/'summary2.json')['fresh'],True)
    total=sum(r['samples'] for r in a.values())
    assert total==sum(r['samples'] for r in SOURCES.values())
    print('independent cards',len(BANKS),'draws',total)
    return dict(estimates=a,sources=SOURCES,count=total)


if __name__=='__main__':
    z=main()
    path=ROOT/'overview.json'
    if sys.argv[1:]==['--write']:
        with path.open('x') as f:
            json.dump(z,f,separators=(',',':'),allow_nan=False)
            f.write('\n')
    else:
        old=read(path)
        assert old['sources']==z['sources'] and old['count']==z['count']
        for name,row in z['estimates'].items():
            for k,d in row['direct'].items():
                for obs,v in d.items():
                    same(v,old['estimates'][name]['direct'][k][obs])
