# SPDX-License-Identifier: Apache-2.0
"""Test the independently fitted second layer with the same engine."""
import trail
from trail import np, json, Path, root, sys, time, ProcessPoolExecutor, old, new

def job(arg):
    s,i = arg
    folder = Path('order') if s in old else root
    with np.load(folder/f'phys{s}.npz') as d:
        row = tuple(d[k][i:i+600] for k in ['x','u','v','e','w','log'])
    return next(trail.trajectory(row,.5,2,[2]))[1]

if __name__=='__main__':
    z = json.loads(Path('order/next.json').read_text())
    p = np.array(z['p'][:6])
    a = np.array(z['params']['compact'])
    trail.par = np.r_[p,a[:6]]
    trail.square = 4096*a[6]/p[0]**2
    with ProcessPoolExecutor(2) as pool:
        for s in [old[0]]+new:
            if s in new:
                while not (root/f'phys{s}.npz').exists(): time.sleep(2)
                time.sleep(1)
            m = np.concatenate(list(pool.map(job,[(s,i) for i in range(0,9600,600)])))
            arm = trail.eval_at(m,[1,1,0,0,0,0])
            if s in old:
                other = np.load(f'order/next{s}.npz')['compact']
                assert np.ptp(arm[:,:,0]-other[:,:,0])<1.e-9
                np.testing.assert_allclose(arm[:,:,1],other[:,:,1],atol=1.e-7,rtol=0)
            else:
                np.save(root/f'prior{s}.npy',arm)
            print(s,flush=True)
