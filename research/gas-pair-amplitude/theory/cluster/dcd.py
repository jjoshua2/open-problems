"""Pair amplitudes of a closed-shell cell from the distinguishable-cluster equations (Kats and Manby 2013), all plane waves with |K|^2 <= top.
T[i, j, a]: electrons i, j of opposite spin go to a and b = i + j - a. Units of derive.py: lengths in rs, energies in 1/rs^2 Ha, v(p) = V(p) / volume, v(0) = 0.
Linear terms: particle-particle and hole-hole ladder, direct ring, particle-hole ladders; quadratic terms: direct ring and half of the self-energy terms.
usage: dcd.py lattice N_up rs top   prints the correlation energy"""
import sys, time
import numpy as np


class DCD:
    def __init__(s, waves, up, rs, b, top, log=None):
        s.up, s.rs, s.b, s.N = up, rs, b, 2 * up; n2 = (waves ** 2).sum(1); s.sea = waves[:up]; s.vir = waves[up:][n2[up:] <= top * (1 + 1e-9)]; m = len(s.vir)
        s.c = c = 3 * rs / s.N / b ** 2; inv = lambda d2: np.where(d2 > 0, c / np.maximum(d2, 1), 0.); sq = lambda A, B: ((A[:, None] - B[None]) ** 2).sum(-1)
        s.Voo, s.Vov = inv(sq(s.sea, s.sea)), inv(sq(s.sea, s.vir)); g = (s.vir ** 2).sum(1); s.Vvv = inv(np.maximum(g[:, None] + g[None] - 2 * s.vir @ s.vir.T, 0)).astype(np.float64)
        s.eo, s.ev = b * b * (s.sea ** 2).sum(1) / 2 - s.Voo.sum(1), b * b * g / 2 - s.Vov.sum(0); M = 2 * int(np.sqrt(top) + 2 * np.sqrt((s.sea ** 2).sum(1).max())) + 4
        at = np.full((M,) * 3, m); at[tuple(s.vir.T)] = np.arange(m); so = np.full((M,) * 3, up); so[tuple(s.sea.T)] = np.arange(up); s.at = at; s.so = so
        s.B = at[tuple(np.moveaxis(s.sea[:, None, None] + s.sea[None, :, None] - s.vir[None, None], -1, 0))]; s.ok = s.B < m; s.jp = so[tuple(np.moveaxis(s.sea[:, None, None] + s.sea[None, :, None] - s.sea[None, None], -1, 0))]
        ev = np.append(s.ev, 0.); s.D = s.ev[None, None] + ev[s.B] - s.eo[:, None, None] - s.eo[None, :, None]; s.I, s.J = np.ogrid[:up, :up]; s.I = s.I[..., None]; s.J = s.J[..., None]; s.log = log

    def swap(s, X):
        """X[j, i, b]"""
        P = np.concatenate([X, np.zeros(X.shape[:2] + (1,))], 2); return P[s.J, s.I, s.B]

    def bar(s, X):
        """X[i, j, b]: exchange partner"""
        P = np.concatenate([X, np.zeros(X.shape[:2] + (1,))], 2); return P[s.I, s.J, s.B]

    def energy(s, T): return (s.Vov[:, None] * (2 * T - s.bar(T))).sum() / s.rs ** 2 / s.N

    def rest(s, T, half=.5):
        """everything but D T"""
        Tt = 2 * T - s.bar(T); up, m = s.up, len(s.vir); R = np.concatenate([Tt.sum(1), np.zeros((up, 1))], 1); X = np.append(np.einsum('kla,ka->a', Tt, s.Vov), 0.); Y = np.einsum('ila,ia->i', Tt, s.Vov)
        out = s.Vov[:, None] * (1 + R[:, None, :m]) * (1 + R[s.J, s.B]); out += (T.reshape(-1, m) @ s.Vvv).reshape(up, up, m)                      # rings, particle-particle ladder
        Z = -np.einsum('kj,ika->ija', s.Voo, T, optimize=True) - np.einsum('ki,kja->ija', s.Voo, T, optimize=True); out += Z + s.swap(Z)              # particle-hole ladders
        P = np.concatenate([T, np.zeros((up, 1, m))], 1)
        for i in range(up):
            for k in range(up):
                if k != i: out[i] += s.Voo[i, k] * P[k, s.jp[i, :, k]]                                                                               # hole-hole ladder
        out -= half * T * (X[None, None, :m] + X[s.B] + Y[:, None, None] + Y[None, :, None]); return out * s.ok

    def solve(s, rounds=60, tol=1e-8, keep=8):
        T = -s.Vov[:, None] / s.D * s.ok; Ts, Rs = [], []; e = s.energy(T)
        for n in range(rounds):
            new = -s.rest(T) / s.D; r = new - T; Ts.append(new); Rs.append(r); Ts, Rs = Ts[-keep:], Rs[-keep:]; k = len(Rs); G = np.ones((k + 1, k + 1)); G[k, k] = 0
            for x in range(k):
                for y in range(x + 1): G[x, y] = G[y, x] = np.vdot(Rs[x], Rs[y])
            G[:k, :k] /= G[:k, :k].max(); c = np.linalg.solve(G, np.eye(k + 1)[k])[:k]; T = sum(a * t for a, t in zip(c, Ts)); old, e = e, s.energy(T)
            if s.log: print('round %2d  E_c %.7f  change %.1e' % (n, e, abs(r).max()), flush=True)
            if abs(r).max() < tol * abs(T).max(): break
        s.T = T; return T


if __name__ == '__main__':
    import os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from derive import CELLS, vectors
    lattice, up, rs, top = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); N = 2 * up; b = 2 * np.pi / (4 * np.pi * N * CELLS[lattice] / 3) ** (1 / 3)
    w = np.array(sorted(vectors(lattice, top), key=lambda v: (sum(x * x for x in v), v))); t = time.time(); c = DCD(w, up, rs, b, top, 1); print(len(c.vir), 'empty waves, setup %.1f s' % (time.time() - t)); c.solve(); print('E_c per electron %.7f, total %.6f, %.1f s' % (c.energy(c.T), c.energy(c.T) * N, time.time() - t))
