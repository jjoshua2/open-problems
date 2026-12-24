"""python carry.py SOURCE.npz INSTANCE.json OUT.npz [--walkers 1024]: a trained crystal as the start for another size, density or spin.
The numbers of the sums stay (those in U grow like sqrt(rs)); pair function and density waves are the harmonic theory of the new cell plus what training added to the theory in the old one.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse

from train import *
from start import *


def refit(f, r, w, rc, K):
    """coefficients of the radial functions of a cell with range rc for the values f at distances r, weights w; smooth where nothing is known"""
    B = np.asarray(radial(jnp.asarray(r), rc, K)) * np.sqrt(w)[:, None]
    d = np.diff(np.eye(K), 3, axis=0)
    return np.linalg.solve(B.T @ B + 1e-6 * np.trace(B.T @ B) / K * (d.T @ d + 1e-3 * np.eye(K)), B.T @ (f * np.sqrt(w)))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('source')
    ap.add_argument('instance')
    ap.add_argument('out')
    ap.add_argument('--walkers', type=int, default=1024)
    ap.add_argument('--shells', type=int, default=0, help='of density waves; as many as the source has when 0')
    a = ap.parse_args()
    s, i0, p0 = load(a.source)
    p0 = complete(p0)
    i1 = json.load(open(a.instance))
    (n0, rs0), (n1, rs1) = ((int(i['params']['N_up']) + int(i['params']['N_dn']), float(i['params']['rs'])) for i in (i0, i1))
    c0, c1 = Cell(i0['lattice'], n0), Cell(i1['lattice'], n1)
    K0, K1 = p0['u0'].shape[1], int(np.ceil(c1.rc / STEP)) + 1
    sh0, sh1 = len(p0['c']), a.shells or len(p0['c'])
    P0 = lattice_of(i0)[4]
    lattice, site, down, extra, P1 = lattice_of(i1)
    t0, t1 = start(c0, P0, K0, sh0)[0], start(c1, P1, K1, sh1)
    exact, t1 = t1[2], t1[0]
    g0, g1 = np.sqrt(rs0), np.sqrt(rs1)
    r = np.linspace(0.02, c1.rc, 400)
    w = np.where(r < 0.5, 1e-4, np.where(r < 1.2, 0.3, 1.0))
    rounds, kinds = len(p0['top']), len(p0['u0'])
    value = lambda u: np.asarray(radial(jnp.asarray(r), c0.rc, K0)) @ u
    p = {k: v for k, v in p0.items() if k not in ('order', 'star', 'f', 'm')}
    for q in range(rounds):
        u = [refit(value(p0[f'u{q}'][k] / g0 - (t0['u'] if q == 0 else 0)), r, w, c1.rc, K1) + (t1['u'] if q == 0 else 0) for k in range(kinds)]
        p[f'u{q}'] = np.array(u) * g1
        for k in 'HVW':
            p[f'{k}{q}'] = p0[f'{k}{q}'] * g1 / g0
    k0, k1 = np.sqrt(c0.shells[:sh0]), np.sqrt(c1.shells[:sh1])
    p['c'] = (t1['c'] + np.interp(k1, k0, p0['c'] / g0 - t0['c'])) * g1
    p['b'] = np.interp(k1, k0, p0['b'])
    p['wave'] = np.stack([orbitals(c1, len(X) + (0 if extra is None else len(extra[i])), lattice, X[0], None if extra is None else extra[i]) for i, X in enumerate(site)])
    p |= dict(lattice=lattice, down=down, reach=np.minimum(p0.get('reach', c0.rc), c1.rc))
    p['f'], p['m'] = p0['f'] * g1 / g0, p0['m']  # functions of the order of the charge, and of the spins if there are both
    p['order'], p['star'] = waves_of(p)
    more = int(p['star'].max()) + 1 - p['f'].shape[1]
    if more > 0:
        p['f'], p['m'] = (np.concatenate([np.zeros((len(v), more, 3)), v], 1) for v in (p['f'], p['m']))
    elif more < 0:
        p['f'], p['m'] = p['f'][:, -more:], p['m'][:, -more:]
    rng = np.random.default_rng(0)
    X = site.reshape(-1, c1.dim)
    X = np.concatenate([X, rng.random((n1 - len(X), c1.dim)) * c1.box]) if len(X) < n1 else X
    x = (X[None] + rng.normal(size=(a.walkers, n1, c1.dim)) * 0.8 / rs1**0.25).reshape(a.walkers, -1) * rs1
    eng, tau = Engine(i1, p), 0.05 * rs1**1.5 / n1 ** (1 / 3)
    for i in range(12):
        x, _, ac = eng.sample(p, x, tau, 10, i)
        tau *= np.exp(1.5 * (ac - 0.6))
    e = eng.energy(p, x)[0] / n1 * 1e6
    lat = madelung(P1) / rs1 + exact / rs1**1.5
    np.savez(a.out, instance=json.dumps(i1), site=site, x=x, tau=tau, **{'p_' + k: np.asarray(b) for k, b in p.items()})
    print('%d numbers; harmonic crystal %.1f uHa per electron; sampled %.1f +- %.1f, spread %.1f, acceptance %.2f' % (eng.size, lat * 1e6, e.mean(), e.std() / len(e) ** 0.5, e.std(), ac))
