# SPDX-License-Identifier: Apache-2.0
"""Fresh Wide order on the same paths as the signed absolute energies."""
import json
import resource
import time

import numpy as np

from train import WORK, OUTPUT, compact, sha
from uncertainty import _motion
from widecarry import order


def bank(rs,p,i,t,coordinates=False):
    k=('wide' if rs==31 else 'rs32')+f'{p}{i}1{t}'
    card=OUTPUT/(k+'.json')
    job=json.loads(card.read_bytes())
    c=job['cfg']
    assert (c['rs'],c['phase'],c['rep'],c['tw'],c['n'])==(rs,p,i,t,128)
    with np.load(WORK/(k+'.npz'),allow_pickle=False) as f:
        assert json.loads(f['meta'].item())==c
        y=f['rows']
        assert y.dtype==np.float64 and y.shape==(12,4096,16) and np.isfinite(y).all()
        if coordinates:
            x=f['x']
            assert x.shape==(12,4096,128,2) and x.dtype==np.float64 and _motion(x,k)==job['motion']
        else:
            x=None
    for j in (1,2,3,6,7,10,13):
        col=job['columns'][j]
        a=y[:,:,0]
        v=np.stack([(a*y[:,:,j]).sum(1),a.sum(1)],axis=1)
        np.testing.assert_allclose(v,np.asarray(job['sums'])[:,job['names'].index(col)],rtol=1.e-10,atol=1.e-7)
    return x,y,dict(key=k,sha256=sha(card))


def measure(rs,p,i,t):
    x,y,id=bank(rs,p,i,t,True)
    # The path already samples Wide. Both estimators here must agree identically.
    z=np.zeros((12,4096,1,2))
    r=order(x,y[:,:,0],z)
    assert r['wide']==r['original']
    u=r['wide']
    mass=y[:,::64,0]
    np.testing.assert_allclose(u['Bragg'][0],np.average(y[:,::64,13],weights=mass),atol=1.e-12,rtol=0.)
    print(id['key'],u['Bragg'],u['global6'],flush=True)
    return dict(**id,order=u)


def pool(rows):
    def avg(k):
        a,b=np.array([r['order'][k] for r in rows]).T
        return [a.mean(),np.linalg.norm(b)/len(rows)]
    return {k:avg(k) for k in rows[0]['order'] if k!='ESS'}


def main():
    start=time.monotonic()
    out={}
    for rs in [31,32]:
        out[rs]={}
        for p in 'GC':
            jobs=[measure(rs,p,i,t) for i in range(6) for t in (0,1)]
            out[rs][p]=dict(both=pool(jobs),tw10=pool(jobs[::2]),tw11=pool(jobs[1::2]),jobs=jobs)
    compact(OUTPUT/'onpath.json',dict(data=out,seconds=time.monotonic()-start,
                                     peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    main()
