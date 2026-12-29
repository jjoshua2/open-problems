# SPDX-License-Identifier: Apache-2.0
"""Rebuild independent, bridge and Hermitian contrasts in each start stratum.

CPU-only, compact cards only. Delete complete chains, recompute every weight.
"""
import json
from math import fsum, hypot, sqrt
from pathlib import Path
import sys
from reduce21 import read, law, check_unique, same, combine, DATA

def sums(rows):
    return [fsum(c) for c in zip(*rows)]

def reduce(a,b):
    # u and v estimate matched masses using the other law. Dropping a
    # chain changes both the raw ratios and the cross-law normalization.
    y,z=a[1],b[0]
    r=[z*i+y*j for i,j in zip(a,b)]
    lo,hi=r[2],r[3]
    raw=r[4]/lo-r[5]/hi
    cross=r[12]/sqrt(lo*hi)
    return [a[14]/a[15]-b[14]/b[15],raw,raw-cross,cross,
            a[16]/a[17],b[16]/b[17],r[6]/sqrt(lo*hi)]

FIELDS=['direct','rawBridge','signed','cross','balanceA','balanceB','overlap']

def jack(x,y):
    a,b=sums(x),sums(y)
    result=reduce(a,b)
    def err(k):
        u=x if k==0 else y
        f=[]
        for i in range(len(u)):
            drop=sums(u[:i]+u[i+1:])
            f.append(reduce(drop,b) if k==0 else reduce(a,drop))
        n=len(u)
        return [sqrt((n-1)/n*fsum((v-fsum(g)/n)**2 for v in g)) for g in zip(*f)]
    return {k:[v,hypot(e,h)] for k,v,e,h in zip(FIELDS,result,err(0),err(1))}

def one(card):
    banks=card['sources']
    check_unique(banks)
    samples=[]
    for j,name in enumerate(banks):
        data=law(name)
        assert card['banks'][j]==data['bank'] and data['cfg']['ids']==card['ids'][j]
        m=data['names'].index('E')
        k=data['names'].index('B')
        vals=data['sums']
        chunk=card['chainSums'][j]
        assert len(chunk)==len(vals)==64 and all(len(r)==14 for r in chunk)
        samples.append([r+row[m]+row[k] for r,row in zip(chunk,vals)])
    d={'all':jack(*samples)}
    for i,name in enumerate(['uniform','grid']):
        d[name]=jack(*(x[i::2] for x in samples))
    for a,b in [('rawBridge','gain'),('signed','signedGain'),('cross','hermiticity')]:
        for x,y in zip(d['all'][a],card['stats'][b]['value']):
            same(x,y)
        for x,y in zip([d['uniform'][a][0]-d['grid'][a][0],
                         hypot(d['uniform'][a][1],d['grid'][a][1])],card['stats'][b]['start']):
            same(x,y)
    return d

def main(keys,name):
    cards=[read(k+'angle') for k in keys]
    sources=sum([c['sources'] for c in cards],[])
    assert len(set(sources))==len(sources)
    check_unique(sources)
    rows=[one(c) for c in cards]
    overall={s:{f:combine([x[s][f] for x in rows]) for f in FIELDS} for s in rows[0]}
    d=dict(cards=keys,banks=sources,estimates=rows,average=overall)
    for k,r in overall.items():
        print(name,k,*(tuple(round(a,4) for a in r[f]) for f in FIELDS[:3]))
    raw=json.dumps(d,indent=1,allow_nan=False)+'\n'
    file=DATA/(name+'starts.json')
    if file.exists():
        assert file.read_text()==raw
    else:
        with file.open('x') as f:
            f.write(raw)

if __name__=='__main__':
    assert __debug__
    main(sys.argv[2:],sys.argv[1])
