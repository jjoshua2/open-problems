"""python start.py INSTANCE.json OUT.npz: a crystal state whose pair function, density waves and orbital width come from the vibrations of the lattice (theory.py); all moves zero.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse
import json

from engine import *
from theory import *


def square(n, nup, rs):
    """the same for the lowest crystal that fits a square cell"""
    import crystal as cr

    sites = {57: 56}.get(n, n) if nup == n else n
    P, X, _, _ = cr.lowest(sites, rs)
    P, X, L = P * (n / sites) ** 0.5, X * (n / sites) ** 0.5, (np.pi * n) ** 0.5
    X = X - X[0]
    if nup < n:
        S, Q, down = cr.stripes(P, X, L)
        return Q, S, down, None, P
    extra = None
    if sites < n:  # one electron more than sites: a wave with its zeros on the rows, of the momentum that brings the total one to zero
        k = cr.momentum(P, X, L)
        extra = np.array([[[*(2 * np.pi / L * k), -np.pi / 2 * bool(k.any())]]])
    return P, X[None], np.ones(2), extra, P


def lattice_of(instance):
    """vectors of the lattice on which each spin repeats, sites of either spin, signs of the down spins in its waves, extra waves; and the lattice of all sites"""
    q = instance['params']
    nup, ndn = int(q['N_up']), int(q['N_dn'])
    n = nup + ndn
    if instance['lattice'] == 'bcc':
        m, P = round(n ** (1 / 3)), bcc()
        assert m**3 == n and ndn in (0, nup)
        t = np.stack(np.meshgrid(*[np.arange(m)] * 3, indexing='ij'), -1).reshape(-1, 3)
        X, even = t @ P, t.sum(1) % 2 == 0
        if not ndn:
            return P, X[None], np.ones(3), None, P
        return np.eye(3) * (8 * np.pi / 3) ** (1 / 3), np.stack([X[even], X[~even]]), -np.ones(3), None, P  # the two spins on the two cubic sublattices
    if instance['lattice'] == 'triangular':
        m = round(n**0.5)
        if m * m == n and not ndn:
            P = np.array([[1, 0], [0.5, 3**0.5 / 2]]) * (2 * np.pi / 3**0.5) ** 0.5
            t = np.stack(np.meshgrid(*[np.arange(m)] * 2, indexing='ij'), -1).reshape(-1, 2)
            return P, (t @ P)[None], np.ones(2), None, P
        turned = [(i, j) for i in range(1, m + 2) for j in range(1, i + 1) if i * i + i * j + j * j == n]
        if turned and not ndn:  # the cell vector is i a1 + j a2: a lattice turned against the cell, for example 91 = 81 + 9 + 1 = 36 + 30 + 25; TURN picks one
            i, j = turned[int(os.environ.get('TURN', 0))]
            P = np.array([[1, 0], [0.5, 3**0.5 / 2]]) * (2 * np.pi / 3**0.5) ** 0.5
            x, y = np.array([i, j]) @ P / np.linalg.norm(np.array([i, j]) @ P)
            P = P @ np.array([[x, -y], [y, x]])
            A = np.linalg.inv(np.array([[i, j], [-j, i + j]]) @ P)
            t = np.stack(np.meshgrid(*[np.arange(-n, n + 1)] * 2, indexing='ij'), -1).reshape(-1, 2) @ P
            f = np.round(t @ A, 9)
            X = t[((f >= 0) & (f < 1)).all(1)]
            assert len(X) == n, len(X)
            return P, X[np.argsort((X**2).sum(1))][None], np.ones(2), None, P
    return square(n, nup, float(q['rs']))


def places(c, X, n, walkers, rng):
    """positions of n electrons for every walker: the sites X, and for the electrons beyond their number places of their own in the widest gaps between the sites"""
    out = np.tile(X, (walkers, 1, 1))
    if len(X) < n:
        y = rng.random((4000, c.dim)) * c.box
        y = y[np.argsort(-c.nearest(y[:, None] - X, np)[1].min(1))[:400]]
        out = np.concatenate([out, y[rng.integers(len(y), size=(walkers, n - len(X)))]], 1)
    return out


def empty(kinds, K, G, L, rounds):
    """numbers of all rounds, zero"""
    p = {'b': np.zeros(0)}
    for s in range(rounds):
        p |= {f'u{s}': np.zeros((kinds, K)), f'h{s}': np.zeros(G), f'H{s}': np.zeros(G * (G + 1) // 2), f'V{s}': np.zeros(G * (G + 1) // 2)}
        p |= {f'W{s}': np.zeros(L * (L + 1) // 2), f'e{s}': np.zeros(G), f'E{s}': np.zeros((G, G)), f'B{s}': np.zeros((L, G))} | {f'{k}{s}': np.zeros((G, G)) for k in 'CAL'}
    return p


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('instance')
    ap.add_argument('out')
    ap.add_argument('--rounds', type=int, default=3)
    ap.add_argument('--shells', type=int, default=4)
    ap.add_argument('--first', type=int, default=2, help='first radial function of the sums over neighbours')
    ap.add_argument('--sums', type=int, default=5, help='number of scalar and vector sums, for each kind of partner')
    ap.add_argument('--tensors', type=int, default=3)
    ap.add_argument('--top', type=float, nargs=2, default=[2.0, 1.0], help='limits of the products and of the moves')
    ap.add_argument('--walkers', type=int, default=1024)
    ap.add_argument('--smooth', type=float, default=1e-3)
    a = ap.parse_args()
    inst = json.load(open(a.instance))
    q = inst['params']
    ndn, rs, kinds = int(q['N_dn']), float(q['rs']), 1 + (int(q['N_dn']) > 0)
    n = int(q['N_up']) + ndn
    c = Cell(inst['lattice'], n)
    lattice, site, down, extra, P = lattice_of(inst)
    K = int(np.ceil(c.rc / STEP)) + 1
    o, E, exact = start(c, P, K, a.shells, a.smooth)
    s = np.sqrt(rs)
    p = empty(kinds, K, kinds * a.sums, kinds * a.tensors, a.rounds)
    wave = np.stack([orbitals(c, len(X) + (0 if extra is None else len(extra[i])), lattice, X[0], None if extra is None else extra[i]) for i, X in enumerate(site)])
    p |= dict(wave=wave, t=shares(lambda x: np.exp(-x / (4 * o['a'] * s))), c=o['c'] * s, b=np.zeros(a.shells), u0=np.tile(o['u'] * s, (kinds, 1)), lattice=lattice, down=down, first=np.array(a.first), top=np.tile(a.top, (a.rounds, 1)))
    rng = np.random.default_rng(0)
    x = (places(c, site.reshape(-1, c.dim), n, a.walkers, rng) + rng.normal(size=(a.walkers, n, c.dim)) * 0.8 / rs**0.25).reshape(a.walkers, -1) * rs

    eng, tau = Engine(inst, p), 0.05 * rs**1.5 / n ** (1 / 3)
    for i in range(12):
        x, _, ac = eng.sample(p, x, tau, 10, i)
        tau *= np.exp(1.5 * (ac - 0.6))
    h, spread = eng.means(p, x)
    p |= {f'h{r}': h[r] for r in range(a.rounds)}
    eng = Engine(inst, p)
    e = eng.energy(p, x)[0] / n * 1e6
    lat = madelung(P) / rs + exact / rs**1.5
    np.savez(a.out, instance=json.dumps(inst), site=site, x=x, tau=tau, **{'p_' + k: np.asarray(b) for k, b in p.items()})
    print('%d numbers; harmonic crystal %.1f uHa per electron, this state above it by %.2f in the same theory; width %.3f; sampled %.1f +- %.1f, spread %.1f' % (eng.size, lat * 1e6, (E - exact) / rs**1.5 * 1e6, o['a'], e.mean(), e.std() / len(e) ** 0.5, e.std()))
    print('scalar sums', np.round(h[0], 3), 'spread', np.round(spread[0], 3))
