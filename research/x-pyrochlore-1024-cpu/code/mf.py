import numpy as np, itertools, pair
from lat import pyro
def bonds_disp(kind, ext):
    N, b, c = pyro(kind, ext)
    vecs = {'pyrochlore-cubic': np.eye(3), 'pyrochlore': np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]])}[kind]
    L = np.array(ext) * vecs  # supercell vectors rows
    out = []
    for i, j in b:
        d = c[j] - c[i]
        # minimum image
        best = None
        for k in itertools.product((-1,0,1), repeat=3):
            dd = d + np.array(k) @ L
            if best is None or np.linalg.norm(dd) < np.linalg.norm(best) - 1e-9: best = dd
        out.append((i, j, best))
    return N, out, c
def hop(kind, ext, signs=(1,1,1), flux=None):
    N, bd, c = bonds_disp(kind, ext)
    vecs = {'pyrochlore-cubic': np.eye(3), 'pyrochlore': np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]])}[kind]
    L = np.array(ext) * vecs
    h = np.zeros((N, N))
    for i, j, d in bd:
        g = 1.0
        raw = c[j] - c[i]
        shift = d - raw  # lattice vector crossed
        # which supercell direction
        coef = np.linalg.solve(L.T, shift)
        for a in range(3):
            if abs(coef[a]) > 0.5: g *= signs[a]
        h[i, j] -= g; h[j, i] -= g
    return h
def fs(h, nocc=None):
    N = len(h); nocc = nocc or N // 2
    e, v = np.linalg.eigh(h)
    gap = e[nocc] - e[nocc-1]
    U = v[:, :nocc]
    return U @ U.T, gap, e
