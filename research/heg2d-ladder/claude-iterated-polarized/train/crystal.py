"""Electron crystals in the square cells of the 2D electron gas.
crystal.py                       table of the lowest crystal of every cell: its classical energy M / rs, zero-point energy Z / rs^1.5 and an estimate of its energy
crystal.py START.npz OUT.npz     puts the electrons of a liquid start (carry.py) near the sites of the lowest crystal: periodic Gaussians instead of plane
                                 waves (state.sites). --alpha: their exponent at rs 1, it grows like sqrt(rs); --pinned: sites that do not move with the electrons

A crystal with N electrons fits the square cell only with some strain. All lattices with N points per cell are tried. Lengths in units of rs."""

import argparse
import os

import numpy as np
from scipy.special import erfc


class Cell:
    """N classical electrons in a periodic cell (square unless A, rows: cell vectors) with a uniform background, Ewald sums"""

    def __init__(s, N, A=None):
        s.N, s.A = N, np.eye(2) * np.sqrt(np.pi * N) if A is None else A
        s.area = abs(np.linalg.det(s.A))
        s.eta = 1.6 * np.sqrt(np.pi / s.area)
        n = np.array([(i, j) for i in range(-3, 4) for j in range(-3, 4)])
        s.R = n @ s.A
        m = np.array([(i, j) for i in range(-9, 10) for j in range(-9, 10) if (i, j) > (0, 0)])
        G = m @ (2 * np.pi * np.linalg.inv(s.A).T)
        g = np.linalg.norm(G, axis=1)
        some = g / (2 * s.eta) < 5.5
        s.G, g = G[some], g[some]
        s.w = 4 * np.pi / s.area * erfc(g / (2 * s.eta)) / g
        s.zero = -2 * np.sqrt(np.pi) / (s.eta * s.area)
        r = np.linalg.norm(s.R[n.any(1)], axis=1)
        s.madelung = (erfc(s.eta * r) / r).sum() - 2 * s.eta / np.sqrt(np.pi) + s.w.sum() + s.zero

    def pair(s, d, second=False):
        """repulsion at separations d and its gradient, or its second derivatives"""
        d = d - np.round(d @ np.linalg.inv(s.A)) @ s.A
        x = d[:, None] + s.R
        r2 = (x**2).sum(-1)
        r = np.sqrt(r2)
        e, g = erfc(s.eta * r), 2 * s.eta / np.sqrt(np.pi) * np.exp(-(s.eta**2) * r2)
        p, a = -(e / r + g) / r2, d @ s.G.T
        c = np.cos(a) * s.w
        if second:
            q = (3 * (e / r + g) / r2 + 2 * s.eta**2 * g) / r2
            return np.einsum('mk,mka,mkb->mab', q, x, x) + p.sum(1)[:, None, None] * np.eye(2) - np.einsum('mg,ga,gb->mab', c, s.G, s.G)
        return (e / r).sum(1) + s.zero + c.sum(1), (p[..., None] * x).sum(1) - (np.sin(a) * s.w) @ s.G

    def energy(s, X):
        """total energy and the forces' negative"""
        i, j = np.triu_indices(len(X), 1)
        v, g = s.pair(X[i] - X[j])
        f = np.zeros_like(X)
        np.add.at(f, i, g), np.add.at(f, j, -g)
        return v.sum() + len(X) * s.madelung / 2, f

    def modes(s, X):
        """squares of the frequencies of small vibrations at rs = 1"""
        n = len(X)
        i, j = np.triu_indices(n, 1)
        h, D = s.pair(X[i] - X[j], True), np.zeros((n, n, 2, 2))
        D[i, j] = D[j, i] = -h
        D[np.arange(n), np.arange(n)] = -D.sum(1)
        return np.linalg.eigvalsh(D.transpose(0, 2, 1, 3).reshape(2 * n, 2 * n))


def lattices(N):
    """all lattices with N points in the square cell: their vectors (rows) and points"""
    A = np.eye(2) * np.sqrt(np.pi * N)
    for a in range(1, N + 1):
        if N % a == 0:
            for b in range(N // a):
                P = np.linalg.inv(np.array([[a, 0], [b, N // a]], float)) @ A
                yield P, np.array([(i, j) for i in range(a) for j in range(N // a)]) @ P


def shortest(P):
    """the shortest pair of vectors of a lattice"""
    P = P.copy()
    while True:
        if P[0] @ P[0] > P[1] @ P[1]:
            P = P[::-1].copy()
        k = np.round(P[0] @ P[1] / (P[0] @ P[0]))
        if k == 0:
            return P
        P[1] -= k * P[0]


# energy of the infinite crystal beyond its harmonic vibrations, from the fit of Drummond and Needs, Phys. Rev. Lett. 102, 126402 (2009)
beyond = lambda rs: 0.113743 / rs**2 - 1.184994 / rs**2.5 + 3.09761 / rs**3


def momentum(P, X, L):
    """total momentum of a crystal with one electron per site, units of 2 pi / L. Moving it by a lattice vector exchanges sites; if there is an even number of
    them this can be an odd permutation, which turns the sign of the determinant. Then the momentum is half a reciprocal vector instead of zero"""
    odd = []
    for p in P:
        d = (X + p)[:, None] - X[None]
        to, left, cycles = (np.abs(d - L * np.round(d / L)).sum(-1)).argmin(1), set(range(len(X))), 0
        while left:
            i, cycles = left.pop(), cycles + 1
            while (i := to[i]) in left:
                left.remove(i)
        odd.append((len(X) - cycles) % 2)
    k = np.array(odd) / 2 @ (np.linalg.inv(P).T * L)
    assert abs(k - np.round(k)).max() < 1e-6
    return np.round(k)


def hole(P, X, L):
    """orbitals of a crystal with one electron less than sites: all combinations of the site orbitals but the one of highest kinetic energy"""
    m = np.array([(i, j) for i in range(-20, 21) for j in range(-20, 21)])
    k, G = 2 * np.pi / L * m, m @ (2 * np.pi * np.linalg.inv(P).T)
    k = k[np.linalg.norm(k, axis=1) < 1.2 * np.linalg.norm(G[m.any(1)], axis=1).min()]
    away = ((k[:, None] - G) ** 2).sum(-1).min(1)  # distance from the nearest reciprocal vector
    v = np.cos(X @ k[np.argmax(away)])
    return np.linalg.svd(np.eye(len(X)) - np.outer(v, v) / (v @ v))[0][:, : len(X) - 1]


def stripes(P, X, L):
    """splits the points of a lattice into two sublattices for the two spins, in stripes along the longest of the three shortest vectors that fits the cell:
    their points, the vectors of the first one, and the weights (+1 or -1) of the second in the two density waves dual to these vectors"""
    P = P if P[0] @ P[1] < 0 else np.array([P[0], -P[1]])
    three = sorted((P[0], P[1], -P[0] - P[1]), key=lambda v: -v @ v)
    for i, along in enumerate(three):
        across = 2 * three[(i + 1) % 3]
        Q = np.array([along, across])
        T = np.eye(2) * L @ np.linalg.inv(Q)
        if abs(T - np.round(T)).max() < 1e-6:
            at = np.round((X - X[0]) @ np.linalg.inv(Q) * 2).astype(int) % 2
            up = ~at.any(1)
            assert up.sum() * 2 == len(X)
            G = 2 * np.pi * np.linalg.inv(Q).T
            return np.stack([X[up], X[~up]]) - X[up][0], Q, np.sign(np.cos((X[~up][0] - X[up][0]) @ G.T))
    raise SystemExit('no stripes of two spins fit this crystal')


def lowest(N, rs, look=6):
    """the stable lattice with the lowest energy at rs: vectors, points, M, Z"""
    c, best = Cell(N), []
    for P, X in lattices(N):
        best.append((c.pair(X[1:] - X[0])[0].sum() / 2 + c.madelung / 2, len(best), P, X))
    out = []
    for M, _, P, X in sorted(best, key=lambda b: b[:2])[: 2 * look]:  # mirror images come in pairs
        w = c.modes(X)
        if w[0] > -1e-8:
            Z = np.sqrt(w.clip(0)).sum() / 2 / N
            out.append((M / rs + Z / rs**1.5, len(out), shortest(P), X, M, Z))
    return min(out, key=lambda b: b[:2])[2:] if out else None


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('start', nargs='?')
    ap.add_argument('out', nargs='?')
    ap.add_argument('--alpha', type=float, default=0.06, help='used if the start has no crystal orbitals yet')
    ap.add_argument('--pinned', action='store_true')
    ap.add_argument('--sites', type=int, default=0, help='sites, if not one per electron: one less leaves an extra electron, one more a hole')
    ap.add_argument('--cells', type=int, nargs='*', default=[21, 26, 37, 42, 57, 58, 69, 74, 90, 113, 114])
    a = ap.parse_args()
    if a.start:
        import json

        s = dict(np.load(a.start, allow_pickle=True))
        kw = json.loads(str(s['cfg']))
        N, rs = kw['nup'] + kw['ndn'], kw['rs']
        ns, squeeze = a.sites or N, np.sqrt(N / (a.sites or N))
        P, X, M, Z = lowest(ns, rs)
        P, X = P * squeeze, X * squeeze
        both = kw['ndn'] > 0
        if both:
            assert ns == N and kw['nup'] == kw['ndn']
            X, P, s['p_wave_down'] = stripes(P, X, np.sqrt(np.pi * N))
            for v in [v for v in s if v[2:] in ('f0', 'f2', 'e0', 'e2', 'cl', 'cq')]:  # terms of the liquid with both spins
                del s[v]
        k = a.alpha * np.sqrt(rs) * N / (2 * np.pi)  # exp(-alpha d^2) near a site
        if 'p_gk' not in s:
            s['p_gk'] = np.array([k, k, 0.0])
        s['p_site'] = X
        if ns != N:
            L = np.sqrt(np.pi * N)
            if ns == N - 1:  # an extra electron: a wave with its zeros on the rows of sites, of the momentum that brings the total one to zero
                k = momentum(P, X, L)
                s['p_mix'], s['p_extra'] = np.eye(ns), np.array([[*k, -2 * np.pi / L * k @ X[0] - np.pi / 2 * bool(k.any())]])
            else:
                s['p_mix'] = hole(P, X, L)
        if not a.pinned:
            s['p_lattice'] = P
        rng = np.random.default_rng(1)
        if ns < N:
            X = np.concatenate([X, (P[0] + P[1])[None] / 3])
        X = np.stack([X.reshape(-1, 2) if both else X[rng.permutation(len(X))[:N]] for _ in range(4096)])
        s['x'] = (((X + rng.normal(size=(4096, N, 2)) * 0.6 / rs**0.25) * rs) % (np.sqrt(np.pi * N) * rs)).reshape(4096, -1)
        np.savez(a.out + '.tmp.npz', **s)
        os.replace(a.out + '.tmp.npz', a.out)
        print(
            'crystal with lattice vectors',
            P.round(3).tolist(),
            'M %.6f Z %.4f' % (M, Z),
            'expected energy %.1f uHa per electron' % ((M / rs + Z / rs**1.5 + beyond(rs)) * 1e6),
        )
    else:
        for N in a.cells:
            for rs in (30, 40, 50, 75):
                b = lowest(N, rs)
                print(
                    N,
                    rs,
                    'no stable lattice' if b is None else 'M %.6f Z %.4f  %.1f' % (b[2], b[3], (b[2] / rs + b[3] / rs**1.5 + beyond(rs)) * 1e6),
                    flush=True,
                )
