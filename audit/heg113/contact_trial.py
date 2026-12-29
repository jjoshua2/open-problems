"""Run in qmbl-gas-rounds/train. Fixed CPU diagnostic only, in microhartree/e."""
import hashlib
import json
import sys
import time

import numpy as np
from train import Engine, load

def digest(p):
    h = hashlib.sha256()
    for k, v in sorted(p.items()):
        h.update(k.encode() + str(v.shape).encode() + np.asarray(v, '<f8').tobytes())
    return h.hexdigest()

def measure(E, p, x):
    e, l, sign, lap, g = E.energy(p, x)
    a = 1e6 / E.n
    y = np.stack([e*a, l, -(lap+g)*a/(2*E.rs**2), g*a/(2*E.rs**2)])
    if not np.isfinite(y).all() or not np.all(abs(sign) == 1):
        raise ArithmeticError("bad measurement")
    return y

def trial(s, i, p, start, seed, n, burn, blocks, plain=0):
    E = Engine(i, p, 'double')
    rng = np.random.default_rng(seed)
    assert E.n == E.nup == 113 and E.rs == 75
    tau = float(s['tau'])
    if start == 'uniform':
        x = (rng.random((n, E.n, 2)) * E.cell.box * E.rs).reshape(n, -1)
        tau /= 4
    else:
        x = ((s['site'] + rng.normal(size=(n, E.n, 2))*0.8/E.rs**0.25)*E.rs).reshape(n,-1)
    trace, elapsed = [], time.monotonic()
    if plain:
        step = 0.3*np.sqrt(np.pi)*E.rs
        assert plain % 50 == 0
        G = 2*np.pi*np.linalg.inv(p["lattice"]).T
        for t in range(50, plain+1, 50):
            x, l, ac = E.sample(p, x, step**2, 50, rng.integers(2**62), drift=0)
            step *= float(np.exp(ac - 0.5))
            if t in (50, 250, 500, 1000, 1500, 2000, plain):
                waves = np.exp(1j*x.reshape(n,E.n,2)/E.rs @ G.T)
                order = np.abs(waves.mean(1)).min(1)
                e = measure(E,p,x)[0]
                trace.append(dict(plain=t, mean=float(e.mean()), median=float(np.median(e)),
                              min_order=float(order.min()), median_order=float(np.median(order)),
                              step_size=step, min_log=float(l.min()), median_log=float(np.median(l))))
                print(start, trace[-1],flush=True)
        tau = float(s['tau'])
    for b in range(0, burn+1, 10):
        if b in (0, 50, 100, 200, 400, 800, burn):
            e, l, _, _ = measure(E, p, x)
            trace.append(dict(step=b, median=float(np.median(e)), worst_log=float(l.min()),
                              median_log=float(np.median(l)), tau=tau))
            print(start, b, np.round([e.mean(),np.median(e),l.min(),np.median(l),tau,time.monotonic()-elapsed],2),flush=True)
        if b < burn:
            x, _, ac = E.sample(p, x, tau, 10, rng.integers(2**62))
            tau *= float(np.exp(ac - 0.6))
    data, accepts = [], []
    for _ in range(blocks):
        x, _, ac = E.sample(p, x, tau, 8, rng.integers(2**62))
        x, _, _ = E.sample(p, x, tau/8, 4, rng.integers(2**62), drift=0)
        accepts.append(ac)
        data.append(measure(E, p, x))
    e, l, tl, tg = np.array(data).transpose(1,0,2)
    mu = e.mean(0)
    se = lambda a: float(a.mean(0).std(ddof=1)/np.sqrt(n))
    row = dict(start=start, seed=seed, chains=n, burn=burn, blocks=blocks, trace=trace,
               mean=float(mu.mean()), se=se(e), chain_means=mu.tolist(), acceptance=float(np.mean(accepts)),
               halves=[float(a.mean()) for a in np.array_split(e,2)],
               t_gap=float((tl-tg).mean()), t_se=se(tl-tg), minimum=float(e.min()),
               maximum=float(e.max()), log_min=float(l.min()), log_median=float(np.median(l)),
               seconds=time.monotonic()-elapsed)
    print(start, {k:round(v,3) for k,v in row.items() if type(v)==float},flush=True)
    return row

if __name__ == '__main__':
    name, mode, output, seed, n, burn, blocks, *warm = sys.argv[1:]
    s, i, p = load(name)
    assert mode in ('fixed','raw')
    if mode == 'fixed':
        p['u2'][:,0] = 2*p['u2'][:,1]-p['u2'][:,2]
    np.savez(output+'.npz', **p)
    stats = dict(mode=mode, sha256=digest(p), u2=p['u2'][0,:4].tolist(), tests=[])
    for j,start in enumerate(('ordered','uniform')):
        stats['tests'].append(trial(s,i,p,start,int(seed)+j,int(n),int(burn),int(blocks),int(warm[0]) if warm and j else 0))
        with open(output+'.json','w') as f:
            json.dump(stats,f,allow_nan=False,indent=2)
            f.write('\n')
