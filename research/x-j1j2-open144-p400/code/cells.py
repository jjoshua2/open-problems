"""Cells of this folder: Shastry-Sutherland on the L x L square torus and triangular J1-J2 on the L x M rhombus, sites x M + y (the verifier's order).
name = "ss-16x16-0.7" (J on square bonds, 1 on dimers) or "tri-14x14-0.125" (1 on J1 bonds, J2)."""
import itertools, numpy as np
def cell(name):
    kind, ext, c = name.split("-"); L, M = map(int, ext.split("x")); c = float(c); ix = lambda x, y: (x % L) * M + y % M; R = [(x, y) for x in range(L) for y in range(M)]
    if kind == "ss":
        b = [(ix(x, y), ix(x + a, y + d), c) for x, y in R for a, d in ((1, 0), (0, 1))]
        b += [(ix(x, y), ix(x + 1, y + 1), 1.) for x, y in R if x % 2 == 0 and y % 2 == 0] + [(ix(x + 1, y), ix(x, y + 1), 1.) for x, y in R if x % 2 and y % 2]
    elif kind == "tri": b = [(ix(x, y), ix(x + a, y + d), j) for D, j in ((((1, 0), (0, 1), (-1, 1)), 1.), (((1, 1), (-1, 2), (-2, 1)), c)) for x, y in R for a, d in D]
    elif kind == "sq": b = [(ix(x, y), ix(x + a, y + d), j) for D, j in ((((1, 0), (0, 1)), 1.), (((1, 1), (1, -1)), c)) for x, y in R for a, d in D]
    else: raise ValueError(name)
    return L, M, [q[:2] for q in b], np.array([q[2] for q in b])
def kernel(name, c2, c3):
    """square cells: bonds of H and third neighbours, with the couplings of the factor's kernel (1, c2, c3) and of H (1, J2, 0)"""
    L, M, b, J = cell(name); N = L * M; b3 = [(x * M + y, (x + a) % L * M + (y + d) % M) for x in range(L) for y in range(M) for a, d in ((2, 0), (0, 2))] if c3 else []
    return L, M, b + b3, np.concatenate([np.ones(2 * N), np.full(2 * N, float(c2)), np.full(len(b3), float(c3))]), np.concatenate([J, np.zeros(len(b3))])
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
def classes_neel(L, M, ax=1, ay=1):
    """Pair functions of a state with staggered order on an even x even torus.  f(up i, down j) depends on the sublattice of i and on j - i; inversion, and a spin flip with a shift by one site, leave it the same.  Sites on one sublattice therefore share one function, up on A / down on B and the reverse have one each."""
    N = L * M; I = np.arange(N); x, y = I // M, I % M; dx, dy = x[None] - x[:, None], y[None] - y[:, None]; sg = np.where(dx < 0, ax, 1.) * np.where(dy < 0, ay, 1.); dx, dy = dx % L, dy % M; same = (dx + dy) % 2 == 0; part = np.where(same, 0, 1 + ((x + y) % 2)[:, None])
    a = dx * M + dy; b = (-dx % L) * M + -dy % M; sb = np.where(dx > 0, ax, 1.) * np.where(dy > 0, ay, 1.); lab = part * N + np.minimum(a, b); s = np.where(b < a, sb, 1.) * sg; lab = np.where((a == b) & (sb < 0), -1, lab); u, c = np.unique(lab, return_inverse=True); c = c.reshape(N, N)
    return (c - 1 if u[0] < 0 else c).astype(np.int32), s
def cell_open(name):
    """sqo-LxL-J2: open boundaries, bonds only inside the lattice"""
    kind, ext, c = name.split("-"); L, M = map(int, ext.split("x")); c = float(c); ix = lambda x, y: x * M + y; R = [(x, y) for x in range(L) for y in range(M)]
    b = [(ix(x, y), ix(x + a, y + d), j) for D, j in ((((1, 0), (0, 1)), 1.), (((1, 1), (1, -1)), c)) for x, y in R for a, d in D if 0 <= x + a < L and 0 <= y + d < M]
    return L, M, [q[:2] for q in b], np.array([q[2] for q in b])
_cell = cell
def cell(name):
    return cell_open(name) if name.startswith("sqo-") else _cell(name)
