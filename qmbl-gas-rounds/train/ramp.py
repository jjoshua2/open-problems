"""python ramp.py STATE.npz OUT.npz [--strength A] [--limit b] [--share 0.04] [--walkers 4096]
Puts the ramp towards order into the state of a crystal: U gets -A n (1 - Q/b)^3 where Q, the strength of the lattice's first star at the last coordinates, is below b. Without --limit b is
the point below which a share of the samples at rest lies. Prints what the ramp costs at rest: samples of the state as it was, weighted with exp(2 (new - old log psi)).
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse

from train import *


def strength(E, p, x):
    """Q of every star at the last coordinates, from what the numbers f of the last coordinates do to log psi: d log psi / d f0 = n Q"""
    f = p['f'].copy()
    out = []
    l0 = E.run(p, x, 0)[0]
    for t in range(f.shape[1]):
        g = f.copy()
        g[-1, t, 0] += 1e-3
        out.append((E.run({**p, 'f': g}, x, 0)[0] - l0) / (1e-3 * E.n))
    return np.stack(out, 1)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('state'), a.add_argument('out')
    a.add_argument('--strength', type=float, default=0), a.add_argument('--limit', type=float, default=0), a.add_argument('--share', type=float, default=0.04), a.add_argument('--walkers', type=int, default=4096)
    a = a.parse_args()
    s, inst, p = load(a.state)
    p = complete({k: v for k, v in p.items() if k != 'ramp'})
    E = Engine(inst, p, 'double')
    x = E.sample(p, np.resize(s['x'], (a.walkers, E.n * E.dim)), float(s['tau']), 40, 11)[0]
    Q = strength(E, p, x)
    ramp = np.zeros((p['f'].shape[1], 2))
    ramp[:, 1] = 1
    ramp[0] = a.strength or {3: 0.31, 2: 0.43}[E.dim], a.limit or np.quantile(Q[:, 0], a.share)
    print('Q of the stars at rest', Q.mean(0).round(3), 'spread', Q.std(0).round(3), 'ramp', ramp[0].round(3), 'samples below its limit %.3f' % (Q[:, 0] < ramp[0, 1]).mean())
    new, y = {**p, 'ramp': ramp}, x[Q[:, 0] < ramp[0, 1]]
    N = Engine(inst, new, 'double')
    e0, e1, l = (v[0] for v in (E.energy(p, y), N.energy(new, y), (N.run(new, y, 0)[0] - E.run(p, y, 0)[0],)))
    w, scale = np.exp(2 * l), 1e6 / E.n
    rest = np.median(e0) if len(e0) else 0
    d = (w * (e1 - rest) - (e0 - rest)) * scale  # per sample at rest; the samples above the limit do not change
    print('energy at rest %+.3f +- %.3f uHa per electron, largest change of log psi %.2f' % (d.sum() / len(x), d.std() * len(d) ** 0.5 / len(x), l.min() if len(l) else 0))
    np.savez(a.out, **{**{k: v for k, v in s.items() if k != 'p_ramp'}, 'p_ramp': ramp})
