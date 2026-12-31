"""Pair amplitudes of a closed-shell cell from the distinguishable-cluster doubles equations (Kats and Manby 2013): rings, particle-particle and hole-hole ladders and the attraction between the electron
of one pair and the hole of the other, all with the bare interaction. Nothing fitted. For derive.py (doubles=...), which so far takes T from a ring sum with screened exchange and a factor for the repulsion.

T[i, j, a]: amplitude of i up -> a, j down -> b = i + j - a. usage: doubles.py lattice up rs top   (top: largest |a|^2 in units of (2 pi/edge)^2)"""
import sys

import numpy as np


def amplitudes(cell, top, rounds=100, tol=1e-7, mix=.3, say=False):
    """occupied vectors, empty vectors, T for the cell (derive.Cell or anything with waves, up, b, N, potential)"""
    from derive import vectors
    sq = lambda a: (a ** 2).sum(-1); W = np.array(sorted(vectors(cell.lattice, top), key=lambda v: (sum(x * x for x in v), v))); n = cell.up; occ, emp = W[:n], W[n:]; M = len(emp)
    r = 2 * int(np.sqrt(top)) + int(np.sqrt(sq(occ).max())) * 2 + 3; at = -np.ones((2 * r + 1,) * 3 if not cell.flat else (2 * r + 1, 2 * r + 1, 1), int); at[tuple(emp.T)] = np.arange(M)
    find = lambda v: at[v[..., 0], v[..., 1], v[..., 2]]
    def v(a): m = sq(a); return np.where(m > 0, cell.potential(cell.b ** 2 * np.maximum(m, 1)), 0.)
    f = lambda p: cell.b ** 2 * sq(p) / 2 - v(p[:, None] - occ[None]).sum(1)
    fo, fe = f(occ), f(emp); B = find(occ[:, None, None] + occ[None, :, None] - emp[None, None]); ok = B >= 0; vai = v(emp[None] - occ[:, None]); voo = v(occ[:, None] - occ[None]); vee = v(emp[:, None] - emp[None])
    direct = np.where(ok, vai[:, None], 0.); cross = np.where(ok, vai[None], 0.); D = fe[None, None] + fe[B] - fo[:, None, None] - fo[None, :, None]; T = np.where(ok, -direct / D, 0.)
    pair = {tuple(k): i for i, k in enumerate(occ)}; I, J = np.meshgrid(range(n), range(n), indexing='ij')
    hh = [(i, j, k, pair[tuple(occ[i] + occ[j] - occ[k])]) for i in range(n) for j in range(n) for k in range(n) if tuple(occ[i] + occ[j] - occ[k]) in pair]
    for step in range(rounds):
        R = direct + np.where(ok, (T.reshape(n * n, M) @ vee).reshape(n, n, M), 0.)
        for i, j, k, l in hh: R[i, j] += voo[i, k] * T[k, l]
        L = 2 * direct - cross; X = fe - .5 * (L * T).sum((0, 1)); beta = fo + .5 * (L * T).sum((1, 2)); G = T * (X[None, None] - beta[:, None, None])
        x = T.transpose(1, 0, 2); two = 2 * T - x                       # x[i, k, a] = T[k, i, a]
        Y = np.zeros((n, n, M))                                          # k, j, c: ring vertex, b = j + c - k
        for l in range(n):
            d = B[l]                                                      # [k, c]: l + k - c
            Y += np.where((d >= 0)[:, None], np.take_along_axis(np.broadcast_to(two[l][None], (n, n, M)), np.maximum(d, 0)[:, None].repeat(n, 1), 2), 0.)
        Y = vai[:, None] * (1 + .5 * Y) - .5 * voo[:, :, None]
        for k in range(n):
            c = B[:, k]                                                   # [i, a]
            y = np.where((c >= 0)[None], Y[k][:, np.maximum(c, 0)], 0.)   # [j, i, a]
            G += two[:, k][:, None] * y.transpose(1, 0, 2) - .5 * x[:, k][:, None] * voo[k][None, :, None]
            t = np.take_along_axis(np.broadcast_to(T[k][:, None], (n, n, M)), np.maximum(B, 0), 2); G -= np.where(ok, t, 0.) * voo[k][None, :, None]
        G = np.where(ok, G, 0.); R += G + np.where(ok, np.take_along_axis(G.transpose(1, 0, 2), np.maximum(B, 0), 2), 0.); T = T - mix * np.where(ok, R / D, 0.)
        E = (L * T).sum() / cell.N / cell.rs ** 2; size = np.abs(np.where(ok, R / D, 0.)).max() * cell.N
        if say and step % 5 == 0: print(step, '%.6f %.1e' % (E, size), flush=True)
        if size < tol * 1e3: break
    return occ, emp, T, find, E


if __name__ == '__main__':
    from derive import Cell
    lattice, up, rs, top = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); c = Cell(lattice, up, up, rs, 8, 4, 0, rounds=0); o, e, T, _, E = amplitudes(c, top, say=True)
    print(lattice, up, rs, 'empty orbitals', len(e), 'correlation energy per electron %.6f Ha' % E)
