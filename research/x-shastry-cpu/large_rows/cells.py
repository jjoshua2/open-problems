"""Cells of this folder: Shastry-Sutherland on the L x L square torus and triangular J1-J2 on the L x M rhombus, sites x M + y (the verifier's order).
name = "ss-16x16-0.7" (J on square bonds, 1 on dimers) or "tri-14x14-0.125" (1 on J1 bonds, J2)."""
import itertools, numpy as np
def cell(name):
    kind, ext, c = name.split("-"); L, M = map(int, ext.split("x")); c = float(c); ix = lambda x, y: (x % L) * M + y % M; R = [(x, y) for x in range(L) for y in range(M)]
    if kind == "sso":
        from cells_open import cell_open
        b, J = cell_open(L, c); return L, M, b, J
    if kind == "ss":
        b = [(ix(x, y), ix(x + a, y + d), c) for x, y in R for a, d in ((1, 0), (0, 1))]
        b += [(ix(x, y), ix(x + 1, y + 1), 1.) for x, y in R if x % 2 == 0 and y % 2 == 0] + [(ix(x + 1, y), ix(x, y + 1), 1.) for x, y in R if x % 2 and y % 2]
    elif kind == "tri": b = [(ix(x, y), ix(x + a, y + d), j) for D, j in ((((1, 0), (0, 1), (-1, 1)), 1.), (((1, 1), (-1, 2), (-2, 1)), c)) for x, y in R for a, d in D]
    else: raise ValueError(name)
    return L, M, [q[:2] for q in b], np.array([q[2] for q in b])
def classes(L, M, sup=(2, 2), ax=1, ay=1, symmetric=False):
    """f(i, j) = sgn[i, j] v[cls[i, j]]: the same up to the sign of the boundary (ax, ay = -1: antiperiodic) after a translation by the supercell.
    With antiperiodic signs f(r + L) = -f(r), so pairs are labelled by the first site's cell position and the unwrapped displacement 0 <= d < L."""
    N = L * M; I = np.arange(N); x, y = I // M, I % M; a, b = x % sup[0], y % sup[1]; X, Y = x - a, y - b; lab = np.empty((N, N), np.int64); sg = np.ones((N, N))
    # move site i into the first supercell: j -> j - (X, Y), which wraps when negative
    dx, dy = x[None] - X[:, None], y[None] - Y[:, None]; sg *= np.where(dx < 0, ax, 1) * np.where(dy < 0, ay, 1); lab = (a[:, None] * sup[1] + b[:, None]) * N + (dx % L) * M + dy % M
    if symmetric:       # f(i, j) = f(j, i); a pair may be tied to minus itself, then it is dropped (-1)
        s0 = sg.copy(); l0 = lab.copy(); pick = l0.T < l0; lab = np.where(pick, l0.T, l0); sg = np.where(pick, s0.T, s0); bad = (l0.T == l0) & (s0.T != s0); lab[bad] = -1
        # both orders of one class must agree
    u, c = np.unique(lab, return_inverse=True); c = c.reshape(N, N); 
    if u[0] < 0: c = c - 1
    return c.astype(np.int32), sg
