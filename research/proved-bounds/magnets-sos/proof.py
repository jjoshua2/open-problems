"""Checks one certificate and states the floors it proves, in double precision with every error bounded.

The certificate holds real-space coefficients v(a, b, d), one per class of Gram entries <O_a' T_d O_b> of limited
range, the row of the identity and the multipliers of the equalities. Step 1 works in the infinite lattice: the
coefficients, summed over all entries, must give back the energy up to a remainder that is paid for. Step 2 is done
for each periodic cell: Z(k) = sum over d of v(d) e^(ikd) must be positive at every momentum of that cell, and the
cell must be too large for any product to wrap around. Nothing here depends on how the coefficients were found.
"""
import itertools
import numpy as np

EPS = 2.0**-53


def remainder(P, values, lam):
    """c - (moments of the certificate): value at 1, what the other moments may cost, and the rounding error."""
    total, size = P.c.copy(), abs(P.c) * 20
    for b, A, v in zip(P.blocks, P.A, values):
        many = np.bincount(b.gather, b.sign != 0, minlength=len(v))
        if b.unit is not None:
            many = many + np.bincount(b.row, np.where(np.arange(b.n) == b.unit, 1, 2), minlength=len(v))
        terms = np.diff(A.tocsc().indptr) + 60
        total -= A.T @ (many * v)
        size += terms * (abs(A).T @ (many * abs(v)))
    total -= P.B.T @ lam
    size += (P.B.shape[0] + 60) * (abs(P.B).T @ abs(lam))
    return total[0], (P.most[1:] * abs(total[1:])).sum() * (1 + 1e-9), 4 * EPS * (P.most * size).sum()


def traces(P):
    """Largest possible sum over a of <O_a' O_a> (or of the ground-state form) for each block, from the diagonal entries."""
    out = []
    for b, A in zip(P.blocks, P.A):
        zero = np.nonzero((b.shifts == 0).all(axis=1))[0][0]
        diagonal = [b.row[b.unit] if a == b.unit else b.gather[(zero * b.n + a) * b.n + a] for a in range(b.n)]
        out.append(1.001 * (abs(A) @ P.most)[diagonal].sum())
    return out


def shortest_period(form, vectors, shape):
    v = np.array([np.array(c) * shape @ np.array(vectors) for c in itertools.product(range(-6, 7), repeat=len(shape)) if any(c)])
    return np.einsum("ei,ij,ej->e", v, form, v).min()**.5


def negative_part(b, v, vectors, shape):
    """Bound m with Z(k) >= -m for every momentum k of the cell."""
    n, nd = b.n, len(b.shifts)
    table = (v[b.gather] * b.sign).reshape(nd, n * n)
    spread = np.linalg.norm(abs(table).sum(0)) * (nd + 40) * EPS * 2
    steps = b.shifts @ np.linalg.inv(np.array(vectors))
    assert abs(steps - np.rint(steps)).max() < 1e-6           # the translations belong to this cell
    steps, worst, lowest, done = np.rint(steps).astype(int), 0.0, np.inf, set()
    for m in itertools.product(*map(range, shape)):
        if tuple((-np.array(m)) % shape) in done:             # Z(-k) is the complex conjugate of Z(k)
            continue
        done.add(m)
        angle = 2 * np.pi * ((steps * np.array(m)) % np.array(shape) / np.array(shape)).sum(1)
        Z = (np.cos(angle) @ table + 1j * (np.sin(angle) @ table)).reshape(n, n)
        if b.unit is not None:
            Z[b.unit] = Z[:, b.unit] = 0
            if not any(m):
                Z[b.unit] = Z[:, b.unit] = v[b.row] * b.row_sign
        Z = (Z + Z.conj().T) / 2
        low = np.linalg.eigvalsh(Z)[0]
        lift = max(0.0, -low) * 1.0001 + 1e-13 * np.linalg.norm(Z) + 1e-15
        while True:
            try:
                C = np.linalg.cholesky(Z + lift * np.eye(n))
                break
            except np.linalg.LinAlgError:
                lift *= 2
        error = np.linalg.norm(Z + lift * np.eye(n) - C @ C.conj().T) + 8 * (n + 8) * EPS * np.linalg.norm(abs(C) @ abs(C).T)
        worst, lowest = max(worst, lift + 1.01 * (error + spread)), min(lowest, low)
    return worst, lowest


def check_ranges(P, far, odd, fives, vectors, shape, table=False):
    """No product of the certificate wraps around the cell. The cell of the tables must be twice as wide, so that
    equal keys there mean equivalent matchings of the infinite lattice."""
    dist = P.lat.distances()
    bond = max(dist[a, b] for a, b, j in P.int_bonds)**.5
    reach = max(max(far, odd, fives)**.5 + bond, 2 * bond)      # a commutator adds one end of a bond
    period = shortest_period(P.lat.form, vectors, shape)
    assert period > (2 * reach if table else reach) + 1e-9, (period, reach)
    return period, reach
