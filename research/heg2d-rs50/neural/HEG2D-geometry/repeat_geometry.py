# SPDX-License-Identifier: Apache-2.0
"""Retrospective check on four other archived seeds without using them for fits."""
from depth_geometry import *
import depth_geometry
depth_geometry.counts_test=[12,18,24]
def evaluate(args):
    s,i=args
    z=np.load(src(s))
    a=[z[k][i:i+1200] for k in ('x','u','v','e','w')]
    return np.concatenate([table(*(r[j:j+80] for r in a)) for j in range(0,1200,80)])
if __name__=='__main__':
    seeds=valseeds+newseeds
    with ProcessPoolExecutor(6) as pool:
        jobs=pool.map(evaluate,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            a=np.concatenate([next(jobs) for _ in range(8)])
            assert np.isfinite(a).all()
            tags=[k for n in depth_geometry.counts_test for k in colset(n)]
            z={tag:a[:,j].reshape(24,400,2) for j,tag in enumerate(tags)}
            np.testing.assert_allclose(z['joint'],np.load(f'combined/corr{s}.npz')['joint'],rtol=0,atol=1e-7)
            np.savez_compressed(results/f'repeat{s}.npz',**z)
            print(s,{k:round(pair(x,z['joint'])[0],4) for k,x in z.items()},flush=True)
