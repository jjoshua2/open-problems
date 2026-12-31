"""Checks a certificate and states the floor it proves, in double precision with every error bounded.

For the averaged ground state each Gram matrix G is positive, so sum tr(Z G) >= 0 for positive Z.
Written in moments this sum plus the equalities must reproduce the energy. What is left over is paid
for with the largest size a moment can have. Nothing here depends on how Z was found.
"""
import numpy as np
from mirror import Mirror
from solve import floor

EPS = 2.0**-53
WORDS = {0: 1, 1: 2, 2: 3, 3: 1, 4: 3, 5: 6, 6: 2, 7: 4, 9: 9, 10: 6, 11: 6}    # Pauli words per operator


def not_positive(P, Z):
    """Bound on -sum tr(Z G): each Z is compared with C C', which is positive whatever C is."""
    total = 0.0
    couple = max(int(j) for _, _, j in P.int_bonds)
    touch = 4 * np.bincount(P.int_bonds[:, :2].ravel()).max()       # bonds that touch an operator of up to 4 spins
    for b, weight, Zb in zip(P.families, P.weights, Z):
        assert min(int(j) for _, _, j in P.int_bonds) > 0
        mirror = isinstance(b, Mirror)
        if mirror:                                                  # reflection positivity needs J2 <= J1/2 (REPORT.md)
            assert 2 * P.couplings[1] <= P.couplings[0] and P.couplings[1] >= 0
        source = b.block if mirror else b
        size = np.array([WORDS[t] for t, _ in source.ops]) * source.scale     # norm of each operator, times its scale
        if mirror:
            size = size[b.scale_of]
        trace = b.total * (size**2).sum()
        if b.kind:
            trace *= 4 * touch * 3 * couple                         # |v'[H,v]| <= 2 |v|^2 |H near v|, twice
        for w, z in zip(weight, Zb):
            assert np.array_equal(z, z.T) and np.isfinite(z).all()
            C = np.linalg.cholesky(z)
            error = np.linalg.norm(z - C @ C.T) + 4 * (len(z) + 4) * EPS * np.linalg.norm(abs(C) @ abs(C).T)
            total += 1.01 * w * error * trace
    return total


def rounding(P, Z, lam):
    """Bound on the error of the computed moment coefficients, term by term."""
    out = np.zeros(len(P.keys))
    for b, Zb in zip(P.families, Z):
        A = P.A[b.source]
        s = np.zeros(b.n * b.n)
        for k, W in enumerate(b.real):
            W = abs(W)
            s += np.asarray((W @ (W @ abs(Zb[k])).T).T).ravel() * b.star[k] / b.total
        r = np.bincount(b.gather.ravel(), np.repeat(s, b.total), minlength=A.shape[0])
        A = abs(A)
        # number of additions behind each coefficient, plus 200 units for phases, products and scales
        terms = np.diff(A.tocsc().indptr) + 16 * len(b.k) + b.gather.size // A.shape[0] * 16 + 200 + 8 * len(P.families)
        out += 2 * EPS * terms * (A.T @ r)
    size = abs(P.B).T @ abs(lam)
    return out + 2 * EPS * (P.B.shape[0] + 20) * size + 2 * EPS * (len(P.int_bonds) + 10) * abs(P.c)


def prove(P, Z, lam):
    Z = [[(z + z.T) / 2 for z in Zb] for Zb in Z]
    r = floor(P, Z, lam)[1]
    paid = (P.most[1:] * abs(r[1:])).sum()
    lost = not_positive(P, Z)
    wrong = (P.most * rounding(P, Z, lam)).sum()
    bound = r[0] - 1.001 * (paid + lost + wrong) - 1e-14
    return bound, dict(value=r[0], mismatch=paid, positivity=lost, rounding=wrong)
