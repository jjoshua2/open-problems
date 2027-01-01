"""Rigorous positive-definiteness certificates using float64 proposals plus exact checks.

PD certificate (Rump): if G is nonsingular and || I - G^* A G ||_2 < 1 for the spectral norm,
then A is positive definite. G is a float inverse Cholesky factor, rounded to dyadics, and the
norm is bounded by the Frobenius norm of an exact rational matrix (or by an outward-rounded
floating evaluation with a proven error bound).
Not-PD certificate: an exact rational vector x with x^* A x <= 0.
"""
from fractions import Fraction as F
import numpy as np

def to_complex_matrix(M, scale=1):
    n = len(M)
    return np.array([[(M[i][j][0] + 1j * M[i][j][1]) for j in range(n)] for i in range(n)], dtype=complex) / scale

def dyadic(x):
    return F(float(x))

def exact_pd_verified(M, norms=None, scale_hint=None):
    return _pd(M, norms)

def _pd(M, norms=None):
    """M: Hermitian Gaussian integers (pairs). Returns True if certified PD."""
    n = len(M)
    A = to_complex_matrix(M)
    nrm = np.linalg.norm(A, 2) if n > 1 else abs(A[0, 0])
    if norms is None:
        norms = [1] * n
    sc = 1 / np.sqrt(np.array(norms, dtype=float))
    An = A * np.outer(sc, sc)
    try:
        Lc = np.linalg.cholesky(An)
    except np.linalg.LinAlgError:
        return False
    G = np.linalg.inv(Lc).conj().T * sc[:, None]  # rows scaled so that G^* A G ~ I
    # dyadic G
    Gr = [[dyadic(G[i, j].real) for j in range(n)] for i in range(n)]
    Gi = [[dyadic(G[i, j].imag) for j in range(n)] for i in range(n)]
    # exact E = I - G^* A G ; do products exactly with integer A
    # B = A G
    Br = [[F(0)] * n for _ in range(n)]
    Bi = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s0 = F(0); s1 = F(0)
            for k in range(n):
                a0 = M[i][k][0]; a1 = M[i][k][1]
                if a0 == 0 and a1 == 0:
                    continue
                g0 = Gr[k][j]; g1 = Gi[k][j]
                s0 += a0 * g0 - a1 * g1
                s1 += a0 * g1 + a1 * g0
            Br[i][j] = s0; Bi[i][j] = s1
    # E = I - G^* B
    fro2 = F(0)
    for i in range(n):
        for j in range(n):
            s0 = F(0); s1 = F(0)
            for k in range(n):
                # conj(G_ki) * B_kj
                g0 = Gr[k][i]; g1 = -Gi[k][i]
                b0 = Br[k][j]; b1 = Bi[k][j]
                s0 += g0 * b0 - g1 * b1
                s1 += g0 * b1 + g1 * b0
            e0 = (F(1) if i == j else F(0)) - s0
            e1 = -s1
            fro2 += e0 * e0 + e1 * e1
    return fro2 < 1

def exact_not_pd(M, vec):
    """vec: complex float vector. True if certified x^* M x <= 0 for the dyadic rounding of vec."""
    n = len(M)
    xr = [dyadic(v.real) for v in vec]
    xi = [dyadic(v.imag) for v in vec]
    q = F(0)
    nz = False
    for i in range(n):
        for j in range(n):
            a0 = M[i][j][0]; a1 = M[i][j][1]
            if a0 == 0 and a1 == 0:
                continue
            # conj(x_i) a x_j
            # conj(x_i) = xr_i - i xi_i
            p0 = xr[i] * a0 + xi[i] * a1
            p1 = xr[i] * a1 - xi[i] * a0
            q += p0 * xr[j] - p1 * xi[j]
    for i in range(n):
        if xr[i] or xi[i]:
            nz = True
    return nz and q <= 0
