# SPDX-License-Identifier: Apache-2.0
"""Cartesian and rotated signed divergence follow-up of every failed stencil."""
import time
import sys
import resource
from pathlib import Path
import numpy as np
from live_shape import Shape, OUT
from paths import read, sha, compact, eq
from refine import check


def inspect(root,j,p,t):
    k=f'{p}1{t}'
    a=read(OUT/f'tails{j}.json')['data'][k]['samples']
    misses=[r for r in a if not all(d['passed'] for d in r['checks'])]
    if not misses:
        return []
    assert p=='G'
    card=OUT/f'batch{j}'/(k+'.json')
    d=read(card)
    bank=root/f'shape{j}'/'work'/card.with_suffix('.npz')
    assert sha(bank)==d['bank']
    with np.load(bank,allow_pickle=False) as f:
        x,y=f['x'],f['rows']
    result=[]
    s=Shape(p,t)
    assert d['cfg']['models']==s.models
    for r in misses:
        i,h=r['index']
        w,e,T,B,old,_,P=y[i,h,:7]
        eq(y[i,h],r['row'])
        samples=x[i,h][None]
        scales=[check(u,samples) for u in [s.shared,s]]
        final=scales[-1]
        eq([scales[0]['kinetic']+e-T,final['kinetic']],[old,T],1.e-4)
        eq(T-s.K*final['gradientNorm']**2,B)
        _,H=s.fields(samples,2)
        dl=H[0,2:]
        grad=s.shared.ev(samples,2)[0,5:]
        product=-s.K*(H[0,1]+2*grad@dl+dl@dl)
        eq(P,s.K*dl@dl)
        scale=w/y[:,:,0].sum()
        maxerr=max(abs(c['maximum']) for c in r['checks'])
        print(j,k,r['index'],scale,[q['finalError'] for q in scales],maxerr*scale,product-e+old)
        result.append(dict(index=r['index'],card=k,batch=j,bank=d['bank'],ratioInfluence=scale,
            maximumStencilEffect=maxerr*scale,productError=product-e+old,
            shared=scales[0],shape=final))
    return result


if __name__=='__main__':
    tick=time.monotonic()
    samples=[]
    for j in (1,2):
        for p in 'GC':
            for t in (0,1):
                samples.extend(inspect(Path(sys.argv[j]),j,p,t))
    compact(OUT/'divergence.json',dict(samples=samples,source=sha(Path(__file__)),
        stencil=sha(Path('dilation33/refine.py')),seconds=time.monotonic()-tick,
        peakKiB=resource.getrusage(0).ru_maxrss))
