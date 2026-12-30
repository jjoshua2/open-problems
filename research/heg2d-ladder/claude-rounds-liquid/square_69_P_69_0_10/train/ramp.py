"""python ramp.py STATE.npz OUT.npz [--strength A] [--limit b] [--share 0.04] [--walkers 4096] [--late 0.0725]
Puts the ramp towards order into the state of a crystal: U gets -A n (1 - Q/b)^3 where Q, the strength of the lattice's first star at the last coordinates, is below b. Without --limit b is
the point below which a share of the samples at rest lies. --late C also adds -C n (1 - Q)^3, in the numbers f of the last coordinates: in 2D random starts have their lattice in time, but for another
1,500 moves the energy stays a little too high (slow vibrations), and this term lowers the mean excess of the first tenth of the official samples from 1.1 to 0.4 uHa per electron (69 electrons, rs 75). With electrons between the sites it is (1 - Q/q)^3, q the strength that the relaxed arrangement itself has (--full; 0.81 for 56 sites and one electron more; computed if not given). Prints what the ramp costs at rest: samples of the state as it was, weighted with exp(2 (new - old log psi)).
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
    a.add_argument('--strength', type=float, default=0), a.add_argument('--limit', type=float, default=0), a.add_argument('--share', type=float, default=0.04), a.add_argument('--late', type=float, default=0), a.add_argument('--full', type=float, default=0), a.add_argument('--walkers', type=int, default=4096)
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
    f = p['f'].copy()
    if a.late and not a.full:
        a.full = 1
        if len(s['site'][0]) < E.n == E.nup:  # electrons between the sites
            import crystal as cr

            X = cr.crowded(E.n, s['site'][0])[2]
            a.full = (abs(np.exp(1j * X @ p['order'][:, :-1].T).sum(0)) ** 2).mean() / E.n**2
            print('strength of the lattice waves in the relaxed arrangement %.3f' % a.full)
    f[-1, 0] += np.array([3, -3, 1]) * a.late / (a.full or 1) ** np.arange(1, 4)
    new, y = {**p, 'ramp': ramp, 'f': f}, x if a.late else x[Q[:, 0] < ramp[0, 1]]  # without --late the samples above the limit do not change
    N = Engine(inst, new, 'double')
    e0, e1, l = E.energy(p, y)[0], N.energy(new, y)[0], N.run(new, y, 0)[0] - E.run(p, y, 0)[0]
    l -= a.late and np.median(l)
    w, rest, scale = np.exp(2 * l), np.median(e0) if len(e0) else 0, 1e6 / E.n
    mean = 1 + (w - 1).sum() / len(x)
    d = (w / mean * (e1 - rest) - (e0 - rest)) * scale
    print('energy at rest %+.3f +- %.3f uHa per electron, largest change of log psi %.2f' % (d.sum() / len(x), d.std() * len(d) ** 0.5 / len(x), np.abs(l).max() if len(l) else 0))
    np.savez(a.out, **{**{k: v for k, v in s.items() if k != 'p_ramp'}, 'p_ramp': ramp, 'p_f': f})
