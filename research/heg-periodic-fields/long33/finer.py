# SPDX-License-Identifier: Apache-2.0
"""Check the signed wavefunction divergence in Cartesian and rotated directions."""
import time,resource,sys
from pathlib import Path
import numpy as np
from check import read,sha,write,key
from refine import check
from fresh128 import Shared
from trial33 import binary_hashes
from drift import close

def inspect(base,j,p,t):
    k=key(p,t)
    r=read(Path('long33',f'batch{j}',k+'.json'))
    failed=[q for q in r['points']['tests'] if not q['passed']]
    if not failed: return []
    assert p=='G'
    s=Shared(t)
    c=r['cfg']
    assert c['binary']==binary_hashes() and c['models']==s.models
    bank=base/f'long{j}'/'work/long33'/f'batch{j}'/(k+'.npz')
    assert sha(bank)==r['bank']
    with np.load(bank,allow_pickle=False) as f:
        x,y=f['x'],f['rows']
    out=[]
    for q in failed:
        a,b=q['index']
        close(y[a,b],q['row'])
        w,e,T,B,old=q['row'][:5]
        u=x[a,b][None]
        a1,a2=[check(state,u) for state in (s.prior,s)]
        close([a1['kinetic']+e-T,a2['kinetic']],[old,T])
        close(T-s.K*a2['gradientNorm']**2,B)
        print(j,k,q['index'],[v['finalError'] for v in (a1,a2)])
        out.append(dict(batch=j,card=k,bank=r['bank'],index=q['index'],shared=a2,local=a1,
                        ratioInfluenceScale=w/(r['weights']['E']['mean']*r['count']*r['chains'])))
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    tick=time.monotonic()
    points=[]
    for j in [1,2]:
        for p in 'GC':
            for t in (0,1):
                points.extend(inspect(Path(sys.argv[1]),j,p,t))
    write('long33/finer.json',dict(points=points,script=sha(Path(__file__)),
          stencil=sha(Path('dilation33/refine.py')),seconds=time.monotonic()-tick,
          peakKiB=resource.getrusage(0).ru_maxrss))
