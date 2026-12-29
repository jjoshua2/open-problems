"""A separate uniform-start test with plain all-electron Metropolis throughout.

A short fixed budget, not the verifier. Never clip a tail or discard a chain.
"""
import json
import sys
import time

import numpy as np

from contact_trial import digest, measure
from train import Engine, load

def run(path, param_path, prefix=None):
    _, i, _ = load(path)
    p = dict(np.load(param_path, allow_pickle=False))
    E = Engine(i,p,'double')
    assert E.n == E.nup == 113 and E.rs == 75
    seed, n, burn, blocks = 750313, 48, 2300, 16
    adaptive = prefix == 'adaptive'
    if adaptive:
        from qrec_verify import continuum as C
        cell = C.cell_from_instance(i)
        seed,n,blocks = 750513,32,32
        minimum = max(C.HEG['n_burn'],20*E.n)
        required = lambda step: C.burn_moves(cell,step,minimum,C.HEG['burn_paths'])
    elif prefix:
        blocks = 96
    rng = np.random.default_rng(seed)
    x = (rng.random((n, E.n, 2))*E.cell.box*E.rs).reshape(n,-1)
    step = 0.3*np.sqrt(np.pi)*E.rs
    G = 2*np.pi*np.linalg.inv(p["lattice"]).T
    t = time.monotonic()
    def update(k):
        nonlocal x
        x, _, a = E.sample(p, x, step**2, k, rng.integers(2**62), drift=0)
        return a
    def order():
        return np.abs(np.exp(1j*x.reshape(n,E.n,2)/E.rs @ G.T).mean(1)).min(1)
    trace = []
    j = 0
    while j < (required(step) if adaptive else burn):
        j += 50
        step *= float(np.exp(update(50)-.5))
        if j in (50,500,1000,1500,2000,2300) or j%1000==0 or (adaptive and j>=required(step)):
            e, l, _, _ = measure(E,p,x)
            trace.append(dict(step=j, mean=float(e.mean()), median=float(np.median(e)),
                              min_log=float(l.min()), min_order=float(order().min()),
                              median_order=float(np.median(order())), width=step))
            print(trace[-1],file=sys.stderr,flush=True)
    burn = j
    rows, acc, orders = [], [], []
    for j in range(blocks):
        acc.append(update(E.n))
        rows.append(measure(E,p,x))
        orders.append(order())
        print(j, rows[-1][0].mean(), time.monotonic()-t,file=sys.stderr,flush=True)
    e,l,tl,tg = np.array(rows).transpose(1,0,2)
    def summary(y):
        means = y.mean(0)
        return dict(mean=float(means.mean()),se=float(means.std(ddof=1)/np.sqrt(n)),
                    halves=[float(a.mean()) for a in np.array_split(y,2)],
                    minimum=float(y.min()),maximum=float(y.max()))
    if prefix and not adaptive:
        with open(prefix) as f:
            saved = json.load(f)
        assert saved['sha256']==digest(p) and saved['seed']==seed
        np.testing.assert_array_equal(e[:16], saved['energies'])
        np.testing.assert_array_equal(acc[:16], saved['acceptance'])
    windows = [dict(first=j+1, energy=summary(e[j:j+16]), kinetic_gap=summary((tl-tg)[j:j+16]),
                    order=summary(np.array(orders)[j:j+16]),log=summary(l[j:j+16]))
               for j in range(0,blocks,16)]
    return dict(prefix_matched=bool(prefix) and not adaptive,adaptive=adaptive,windows=windows,seed=seed,sha256=digest(p),chains=n,burn=burn,thin=E.n,blocks=blocks,
                step=step,acceptance=acc,trace=trace,energy=summary(e),kinetic_gap=summary(tl-tg),
                order=summary(np.asarray(orders)),log=summary(l),energies=(e if adaptive else e[:16]).tolist(),
                log_min_per_chain=l.min(0).tolist(),seconds=time.monotonic()-t)

if __name__=='__main__':
    print(json.dumps(run(*sys.argv[1:]),allow_nan=False,indent=2))
