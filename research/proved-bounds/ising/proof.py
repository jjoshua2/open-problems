"""Checks a certificate and states the floor it proves, in double precision with every error bounded.

In the ground state each Gram matrix G is positive, so sum tr(Z G) >= 0 for positive Z. Written in moments this sum plus the
equalities must reproduce the energy. What is left over is paid for with the largest size a moment can have.
Nothing here depends on how Z was found.
"""
import numpy as np
from solve import floor

EPS = 2.0**-53


def not_positive(P, Z):
    """Bound on -sum tr(Z G): each Z is compared with C C', which is positive whatever C is."""
    total = 0.0
    for b, weight, Zb in zip(P.blocks, P.weights, Z):
        # An operator is a product of matrix units, so its norm is at most 1; the sum over translations has norm <= sqrt(nc).
        trace = P.lat.nc * (b.scale**2).sum() * 1.01
        if b.kind:
            sites = max(bin(hi | lo).count("1") for hi, lo in b.ops)
            trace *= 4 * sites * (4 + P.h)                          # |[H, O]| <= 2 |terms of H that touch O|; the table holds twice <O^T (H - E) O>
        for w, z in zip(weight, Zb):
            assert np.array_equal(z, z.T) and np.isfinite(z).all()
            C = np.linalg.cholesky(z)
            error = np.linalg.norm(z - C @ C.T) + 4 * (len(z) + 4) * EPS * np.linalg.norm(abs(C) @ abs(C).T)
            total += 1.01 * w * error * trace
    return total


def rounding(P, Z, lam):
    """Bound on the error of the computed moment coefficients, term by term."""
    out = np.zeros(len(P.keys))
    for i, (b, A, Zb) in enumerate(zip(P.blocks, P.A, Z)):
        s = np.zeros(b.n * b.n)
        for W, star, z in zip(b.real, b.star, Zb):
            W = abs(W)
            s += np.asarray((W @ (W @ abs(z)).T).T).ravel() * star / P.lat.nc
        r = np.bincount(b.gather.ravel(), np.repeat(s, P.lat.nc), minlength=A.shape[0])
        A = P.uncancelled(i) if b.kind else abs(A)
        # number of additions behind each coefficient, plus 200 units for phases, products and scales
        terms = np.diff(A.tocsc().indptr) + 32 * len(b.real) + b.gather.size // A.shape[0] * 16 + 200
        out += 2 * EPS * terms * (A.T @ r)
    size = abs(P.B).T @ abs(lam)
    return out + 2 * EPS * (P.B.shape[0] + 20) * size + 2 * EPS * (4 * P.lat.n + 10) * abs(P.c)


def prove(P, Z, lam):
    Z = [[(z + z.T) / 2 for z in Zb] for Zb in Z]
    assert (P.most > 0).all() and np.isfinite(lam).all() and len(Z) == len(P.blocks) and all(len(a) == len(b.real) for a, b in zip(Z, P.blocks))
    r = floor(P, Z, lam)[1]
    paid = (P.most[1:] * abs(r[1:])).sum()
    lost = not_positive(P, Z)
    wrong = (P.most * rounding(P, Z, lam)).sum()
    bound = r[0] - 1.001 * (paid + lost + wrong) - 1e-13
    assert np.isfinite(bound)
    return bound, dict(value=r[0], mismatch=paid, positivity=lost, rounding=wrong)
