"""Ratios and linear combinations, stratified across independent jobs."""
import json
from pathlib import Path

import numpy as np
from uncertainty import _autocov, _blocks

OUT=Path('guide31/data')
SIZES=(8,32,128,512,1024,2048)


def write(name,obj):
    path=OUT/(name+'.json')
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,allow_nan=False,indent=1,default=lambda x:x.tolist())+'\n')
    tmp.replace(path)


def read(name):
    return json.loads((OUT/(name+'.json')).read_text())


def ratio_rows(y, w):
    return np.stack((w*y,w),axis=2)


def summarize(items,forms=None):
    """items maps names to [numerator,denominator] per draw. forms act on the ratios."""
    forms=forms or {k:{k:1} for k in items}
    mat=np.array([[u.get(k,0.) for k in items] for u in forms.values()])
    assert set().union(*(set(f) for f in forms.values()))<=items.keys()
    data=np.stack(list(items.values()),axis=2)
    m,t,_,d=data.shape
    assert d==2 and m>=6 and m%2==0 and t%2==0 and np.isfinite(data).all()
    def ratios(v):
        num,den=v[...,0],v[...,1]
        assert den.min()>0
        return num/den
    def jack(x):
        v=x.sum(1)
        z=v.sum(0)
        return ratios(z)@mat.T,ratios(z-v)@mat.T
    def se(z):
        return z.std(0)*np.sqrt(len(z)-1)
    value,leave=jack(data)
    totals=data.sum(1)
    w=data[:,:,:,1]
    base=ratios(totals.sum(0))
    per_draw=(data[:,:,:,0]-w*base)/w.mean((0,1))
    influence=per_draw@mat.T
    lrv,diag=_autocov(influence)
    blocks={str(b):np.sqrt(_blocks(influence,b)/(m*t)) for b in SIZES if t>=2*b}
    e1,a=jack(data[::2])
    e2,b=jack(data[1::2])
    h1,c=jack(data[:,:t//2])
    h2,d=jack(data[:,t//2:])
    tail=np.quantile(abs(influence),[.99,.999,1],axis=(0,1))
    stats={}
    for j,k in enumerate(forms):
        stats[k]=dict(value=[value[j],se(leave)[j]],lagSE=diag["lagSE"][j],
            blocks={s:v[j] for s,v in blocks.items()},tau=diag["tau"][j],
            lagLimit=diag["atLimit"][j],influenceVariance=influence[:,:,j].var(),
            influenceQuantiles=tail[:,j],start=[e1[j]-e2[j],np.hypot(se(a)[j],se(b)[j])],
            time=[h1[j]-h2[j],se(c-d)[j]])
    weights={}
    for i,k in enumerate(items):
        v=w[:,:,i]
        weights[k]=dict(mean=v.mean(),sign=v.sum()/abs(v).sum(),
            ESS=v.mean()**2/(v*v).mean(),maxRelative=abs(v).max()/v.mean(),
            minDelete=1-v.sum(1).max()/v.sum(),maxAbs=abs(v).max())
    return dict(stats=stats,weights=weights,names=list(items),forms=forms,
                sums=totals,chains=m,count=t)


def combine(parts):
    """parts contains independent (signed coefficient, stats record) pairs."""
    def add(v):
        return sum(a*v(s) for a,s in parts)
    def err(v):
        return np.sqrt(sum((a*v(s))**2 for a,s in parts))
    def pair(k):
        return [add(lambda s:s[k][0]),err(lambda s:s[k][1])]
    common=set.intersection(*(set(s['blocks']) for _,s in parts))
    assert common
    blocks={b:err(lambda s:s['blocks'][b]) for b in sorted(common,key=int)}
    return dict(value=pair('value'),lagSE=err(lambda s:s['lagSE']),
                blocks=blocks,maxBlockSE=max(blocks.values()),
                start=pair('start'),time=pair('time'))


def pool(records,fields):
    """Keys (batch,phase,twist), rectangular complete design."""
    batches=sorted({k[0] for k in records})
    assert set(records)=={(i,p,t) for i in batches for p in 'GC' for t in (0,1)}
    def estimates(selected,twists):
        d=len(selected)*len(twists)
        def arm(p):
            return [(1/d if p=='G' else -1/d,records[i,p,t]['stats'][k])
                    for i in selected for t in twists]
        report={}
        for k in fields:
            g,c=arm('G'),arm('C')
            report[k]=dict(G=combine(g),C=combine([(-a,b) for a,b in c]),gap=combine(g+c))
        return report
    return dict(all=estimates(batches,[0,1]),
                twists={str(10+t):estimates(batches,[t]) for t in range(2)},
                batches={str(i):estimates([i],[0,1]) for i in batches})
