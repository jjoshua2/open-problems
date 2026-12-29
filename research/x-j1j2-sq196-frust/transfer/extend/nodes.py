"""Flag persistent host-node residence even when every spin configuration moves.
Post-processing on complete, unaltered streams. R=sum of squared host bond
contributions. Transporting these thresholds to a new family requires calibration.
"""
import json
from pathlib import Path
import numpy as np

def inspect(r,xs,block=16):
    if r.shape!=xs.shape[:2] or not np.isfinite(r).all():
        raise ValueError('missing or nonfinite observations')
    hit=r>1e6
    moving=np.any(xs[:,1:]!=xs[:,:-1],axis=2)
    out=[]
    for i,h in enumerate(hit):
        # At least 3/4 of each of two consecutive 16-draw blocks.
        k=len(h)//block
        b=h[:k*block].reshape(k,block).mean(axis=1)>=.75
        alarms=np.flatnonzero(b[1:] & b[:-1])
        if len(alarms):
            end=(int(alarms[0])+2)*block
            out.append(dict(chain=i,first_warning=end,near_draws=int(h.sum()),
                    mobility_through_warning=float(moving[i,:end-1].mean())))
    return dict(large=int(hit.sum()),total=hit.size,advisories=out)

if __name__=='__main__':
    x=np.arange(64)[None,:,None]
    z=np.full((1,64),1e7)
    assert inspect(z,x)['advisories'][0]['first_warning']==32
    z[0,16:]=0
    assert inspect(z,x)['advisories']==[]
    z[0,16:28]=1.e7
    assert inspect(z,x)['advisories'][0]['mobility_through_warning']==1.
    z[0,16]=1
    assert inspect(z,x)['advisories']==[]
    results={}
    for path in sorted(Path('out').glob('*.npz')):
        if path.stem.startswith('tiny-'): continue
        z=np.load(path)
        if 'o' not in z or 'xs' not in z: continue
        d=inspect(z['o'][...,1],z['xs'])
        results[path.stem]=d
        if d['advisories']: print(path,d)
    Path('extend/nodes.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
