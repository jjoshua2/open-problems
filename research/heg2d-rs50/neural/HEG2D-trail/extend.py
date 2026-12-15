# SPDX-License-Identifier: Apache-2.0
"""Longer paths and rounded pair rate, motivated by development-only fits."""
from trail import Path, np, old, new, root, trajectory, eval_at, time, ProcessPoolExecutor
from replay_triads import pair,combine,stats

def chunk(arg):
    s,i = arg
    folder = Path('order') if s in old else root
    with np.load(folder/f'phys{s}.npz') as d:
        row = tuple(d[k][i:i+600] for k in ['x','u','v','e','w','log'])
    return dict(trajectory(row,.2,6,[1,2,3,4,5,6]))

def one(pool,s):
    blocks = list(pool.map(chunk,[(s,i) for i in range(0,9600,600)]))
    data = {}
    for n in range(1,7):
        t = n*.2
        z = np.concatenate([b[n] for b in blocks])
        for k,a in [('full',1.),('reduced',2/3)]:
            data[f'{k}{n}'] = eval_at(z,[a*t,t,0,0,0,0])
    with np.load(root/f'metric{s}.npz') as d:
        data['base'] = d['base'].reshape(24,400,2)
        for n in [1,2,3]:
            t = n*.2
            np.testing.assert_allclose(data[f'full{n}'],eval_at(d[f't{2*n}n{n}'],[t,t,0,0,0,0]),rtol=0,atol=1.e-8)
    np.savez_compressed(root/f'long{s}.npz',**data)
    print(s,flush=True)
    return data

if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        dev = [one(pool,s) for s in old]
        for n in range(1,7):
            a,b = f'reduced{n}',f'full{n}'
            print(n,combine([pair(d[a],d['base']) for d in dev]),combine([pair(d[a],d[b]) for d in dev]),
                  min(stats(d[a])[3] for d in dev),flush=True)
        for s in new:
            while not (root/f'metric{s}.npz').exists(): time.sleep(2)
            time.sleep(1)
            one(pool,s)
