"""Checks a certificate and states the floor it proves, in double precision with every error bounded.

For the averaged ground state each Gram matrix G is positive, so sum tr(Z G) >= 0 for positive Z.
Written in moments this sum plus the equalities must reproduce the energy. What is left over is paid
for with the largest size a moment can have. Nothing here depends on how Z was found.
"""
import numpy as np
from relax import WORDS
from solve import floor

EPS = 2.0**-53


def not_positive(P, Z):
    """Bound on -sum tr(Z G): each Z is compared with C C', which is positive whatever C is."""
    total = 0.0
    couple = max(int(j) for _, _, j in P.int_bonds)
    touch = 4 * np.bincount(P.int_bonds[:, :2].ravel()).max()       # bonds that touch an operator of up to 4 spins
    for b, weight, Zb in zip(P.blocks, P.weights, Z):
        assert min(int(j) for _, _, j in P.int_bonds) > 0
        size = np.array([WORDS[t] for t, _ in b.ops]) * b.scale     # norm of each operator, times its scale
        trace = P.lat.nc * (size**2).sum()
        if b.kind:
            trace *= 4 * touch * 3 * couple                         # |v'[H,v]| <= 2 |v|^2 |H near v|, twice
        for w, z in zip(weight, Zb):
            assert np.array_equal(z, z.T) and np.isfinite(z).all()
            C = np.linalg.cholesky(z)
            error = np.linalg.norm(z - C @ C.T) + 4 * (len(z) + 4) * EPS * np.linalg.norm(abs(C) @ abs(C).T)
            total += 1.01 * w * error * trace
    return total


def rounding(P, Z, lam):
    """Bound on the error of the computed coefficients, each times the largest size of its moment."""
    out, free = np.zeros(len(P.keys)), 0.0
    for b, A, Zb, count, most in zip(P.blocks, P.A, Z, P.count, P.free_most):
        s = np.zeros(b.n * b.n)
        for W, star, z in zip(b.real, b.star, Zb):
            W = abs(W)
            s += np.asarray((W @ (W @ abs(z)).T).T).ravel() * star / P.lat.nc
        r = np.bincount(b.gather.ravel(), np.repeat(s, P.lat.nc), minlength=A.shape[0])
        free += 2 * EPS * (16 * len(b.star) + 16 * count.max() + 200) * (most @ r)
        A = abs(A)
        # number of additions behind each coefficient, plus 200 units for phases, products and scales
        terms = np.diff(A.tocsc().indptr) + 16 * len(b.star) + 16 * count.max() + 200
        out += 2 * EPS * terms * (A.T @ r)
    size = abs(P.B).T @ abs(lam)
    out += 2 * EPS * (P.B.shape[0] + 20) * size + 2 * EPS * (len(P.int_bonds) + 10) * abs(P.c)
    return (P.most * out).sum() + free


def prove(P, Z, lam):
    Z = [[(z + z.T) / 2 for z in Zb] for Zb in Z]
    low, r, _ = floor(P, Z, lam)
    paid = r[0] - low
    lost = not_positive(P, Z)
    wrong = rounding(P, Z, lam)
    bound = r[0] - 1.001 * (paid + lost + wrong) - 1e-14
    return bound, dict(value=r[0], mismatch=paid, positivity=lost, rounding=wrong)
