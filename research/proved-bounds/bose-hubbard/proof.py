"""Checks a certificate for one cell and states the floor it proves, in double precision with every error bounded.

For the ground state all blocks G(k) are positive, and every moment lies between 0 and 1. For positive Z(k)
the sum of tr(Z G) plus the equalities is a combination of moments that must reproduce the energy. A positive
left-over coefficient costs nothing, a negative one is paid (`payment`). How the certificate was found plays no role.
"""
import numpy as np
from relax import Problem, arrays, identity

EPS = 2.0**-53


def tails(A, keys):
    """Every moment is at most 1: a product of matrix units and Q has norm 1, and the only unbounded letters
    allowed are one R (<X R> <= <R> <= <n> = 1) or at most one B and one B' (Cauchy-Schwarz with <B' B> = <R>)."""
    for key in keys:
        letters = [int(c) & 63 for c in np.frombuffer(key.ljust(16, b"\0"), dtype=np.uint16) if c]
        count = [letters.count(x) for x in (A.R, A.B, A.Bd)]
        if count not in ([0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 1, 1]) or max(letters, default=0) > A.Bd:
            return False
    return True


def prices(A, keys):
    """For every moment a bound by a combination of <E_22>, <E_33>, <R> and 1 (columns; M = 3).

    A product X of matrix units with rows a_i and columns b_i has <X> <= (<prod E_aa> + <prod E_bb>) / 2, and a product
    of projectors is at most each of its factors. Q <= R / (M+1), and E_00 = E_22 + 2 E_33 + R - Q in the mean (density 1)."""
    assert A.M == 3
    out = np.zeros((len(keys), 4))
    for row, key in zip(out, keys):
        letters = [int(c) & 63 for c in np.frombuffer(key.ljust(16, b"\0"), dtype=np.uint16) if c]
        if A.B in letters or A.Bd in letters:
            row[3] = 1
        elif A.R in letters:
            row[2] = 1
        elif A.Q in letters:
            row[2] = 1 / (A.M + 1)
        else:
            for side in ([(l - 1) // A.d for l in letters], [(l - 1) % A.d for l in letters]):
                row += np.array([0, 1, 0, 0] if 3 in side else [1, 0, 0, 0] if 2 in side else [1, 2, 1, 0] if 0 in side else [0, 0, 0, 1]) / 2
    return out


def payment(A, keys, r):
    """Smallest known size of the negative part of sum r_m y_m: small terms are first charged to spare interaction energy."""
    price = prices(A, keys)
    single = [int(np.searchsorted(keys, k)) for k in A.canonical(*arrays([(((0, 0), l),) for l in (A.E(2, 2), A.E(3, 3), A.R)], 1))]
    r = r.copy()
    r[0] = 0
    spare = r[single]
    r[single] = 0
    need = price.T @ np.maximum(-r, 0)
    return np.maximum(need[:3] - spare, 0).sum() + need[3]


def loose(grid, v):
    """For each momentum: Z = C C' + error. Returns the largest norm of the error, evaluation of Z included."""
    b, n = grid.b, grid.b.n
    size = np.bincount(b.i * n + b.j, abs(v[b.orbit]))
    # sum over nr distances, angles up to about pi L with a few units of relative error, and the real basis (norm of |W| <= sqrt 2)
    entry = 2 * EPS * 1.01 * (grid.nr + 60 + 20 * b.L) * np.linalg.norm(size)
    worst = 0.0
    for k, z in enumerate(grid.blocks(v)):
        z = (z + z.T) / 2
        try:
            C = np.linalg.cholesky(z)
        except np.linalg.LinAlgError:
            return np.inf
        miss = np.linalg.norm(z - C @ C.T) + 4 * (len(z) + 4) * EPS * np.linalg.norm(abs(C) @ abs(C).T)
        side = 100 * EPS * np.linalg.norm(z[0]) if b.one and k == 0 else 0.0
        worst = max(worst, 1.01 * (miss + entry + side))
    return worst


def prove(T, U, zeta, lam, tau, room=1e-11):
    """zeta: one number per orbit of Gram entries; lam: per equality; tau >= 0: per entry that is a sum of moments."""
    P = Problem(T, U)
    assert tails(T.A, T.keys) and len(tau) == P.sums.shape[0] and (tau >= 0).all()
    zeta = [z.copy() for z in zeta]
    lost = 0.0
    lifts = []
    for a, (b, g) in enumerate(zip(P.blocks, P.grids)):
        least = min(np.linalg.eigvalsh(z)[0] for z in g.blocks(zeta[a]))
        lifts.append(max(room * max(1, abs(zeta[a]).max()) - least, 0))
        zeta[a] += lifts[-1] * identity(b)
        # sum over k of weight times trace G(k) is the sum over all operators of <O' O>, at most the sizes of its terms
        trace = (P.size[a].T @ (identity(b) * g.mult)).sum()
        lost += 1.01 * loose(g, zeta[a]) * trace
    mult = [g.mult for g in P.grids]
    r = P.c - P.from_rows([z * m for z, m in zip(zeta, mult)]) - P.B.T @ lam - P.sums.T @ tau
    size = P.c_size + sum(S.T @ (abs(z) * m) for S, z, m in zip(P.size, zeta, mult)) + P.B_size.T @ abs(lam) + P.sums_size.T @ tau
    wrong = 1.01 * EPS * (2 * T.terms + 200) @ size
    paid = payment(T.A, T.keys, r)
    bound = r[0] - 1.001 * (paid + lost + wrong) - 1e-13
    return bound, dict(value=r[0], mismatch=paid, positivity=lost, rounding=wrong, lift=max(lifts))
