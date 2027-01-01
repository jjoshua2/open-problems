# SPDX-License-Identifier: Apache-2.0
"""Fraction of the target-refit price gain recovered by the unscaled donor."""
from pathlib import Path
import json
import sys
import numpy as np

def read(f):
    return json.loads(Path(f).read_bytes())

def main(p):
    full=[]
    leaves=[]
    for j in range(1,5):
        for t in (0,1):
            r=read(f'map64/cross{j}.json')['records'][p+'1'+str(t)]
            sums=np.array(r['sums'])[:,[r['names'].index(k) for k in ('core','transfer','local')]]
            m=sums.sum(0)
            z=np.vstack((m[None],m-sums))
            assert np.min(z[:,:,1])>0
            mean=z[:,:,0]/z[:,:,1]
            gain=mean[:,0,None]-mean[:,1:]
            full.append(gain[0])
            leaves.append(gain[1:]-gain[0])
    a=np.mean(full,axis=0)
    b=a+np.array(leaves)/len(full)
    assert np.min(b[:,:,1])>.05
    ratio=b[:,:,0]/b[:,:,1]
    def se(v):
        return np.sqrt((v.shape[1]-1)*v.var(axis=1).sum(0))
    panel=read('map64/results4.json')['paired']['all']
    for k,v in [('gainTransfer',b[:,:,0]),('gainLocal',b[:,:,1]),('advantage',b[:,:,1]-b[:,:,0])]:
        np.testing.assert_allclose(se(v),panel[k][p]['value'][1],rtol=0,atol=3.e-9)
    return dict(donorFraction=[a[0]/a[1],se(ratio)],deleteSpan=[ratio.min(),ratio.max()],
                gains=a,minDeletedDenominator=b[:,:,1].min())

if __name__=='__main__':
    out={p:main(p) for p in 'GC'}
    print(json.dumps(out,default=lambda x:x.tolist()))
    path=Path('map64/recovery.json')
    if sys.argv[1:]==['--write']:
        with path.open('x') as f:
            print(json.dumps(out,default=lambda x:x.tolist()),file=f)
    else:
        for p,a in out.items():
            for k,v in a.items():
                np.testing.assert_allclose(v,read(path)[p][k],atol=1.e-9,rtol=0)
