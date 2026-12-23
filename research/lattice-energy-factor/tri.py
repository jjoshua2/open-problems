"""Triangular J1-J2 cells with the projected U(1) Dirac state (fluxes pi and 0 through up and down triangles), nothing trained."""
import numpy as np, pair
def bonds(L, M):
    """J1 and J2 bonds as (i, j, x, y, dx, dy), site = x M + y (the verifier's order: NetKet's Grid of vectors a1, a2)"""
    ix = lambda x, y: (x % L) * M + y % M
    return [[(ix(x, y), ix(x + dx, y + dy), x, y, dx, dy) for x in range(L) for y in range(M) for dx, dy in D] for D in (((1, 0), (0, 1), (-1, 1)), ((1, 1), (-1, 2), (-2, 1)))]
def dirac(L, M, J2, ax=1, ay=-1, T=0.):
    if L % 2: raise ValueError("L must be even")
    b1, b2 = bonds(L, M); N = L * M; h = np.zeros((N, N))
    for i, j, x, y, dx, dy in b1:
        g = 1 if dy == 0 else (-1)**x
        if not 0 <= x + dx < L: g *= ax
        if y + dy >= M: g *= ay
        h[i, j] -= g; h[j, i] -= g
    e, v = np.linalg.eigh(h); gap = e[N // 2] - e[N // 2 - 1]; n = (np.arange(N) < N // 2) * 1. if T == 0 else 1 / (1 + np.exp(np.clip((e - (e[N // 2] + e[N // 2 - 1]) / 2) / T, -700, 700)))
    if T == 0 and gap < 1e-6: raise ValueError("open shell")
    return pair.Cell(N, [q[:2] for q in b1 + b2], np.array([1.] * len(b1) + [J2] * len(b2)), (v * n) @ v.T * N / 2), gap
def warm(L, M, J2, C, seed, ax=1, ay=-1, n=(15, 10, 10, 10, 20)):
    x = np.zeros((C, L * M)); r = dirac(L, M, J2, ax, ay, 2.)[0]; x = r.start(C, seed)
    for k, (T, b) in enumerate(zip((2., 1., .4, .1, 0.), n)): c, _ = dirac(L, M, J2, ax, ay, T); x, *_ = c.run(x, pair.HOST, seed * 10 + k, b, 1, 1, 0, mode=0)
    return c, x
