"""Rigorous PD certificate: float64 evaluation with a proven rounding-error bound.

For IEEE-754 binary64 round-to-nearest, a computed dot product of length n satisfies
|fl - exact| <= gamma_n * sum |terms|, gamma_n = n*u/(1-n*u), u = 2^-53, absent overflow/underflow.
Complex products are bounded componentwise. The Frobenius norm of E = I - G^* A G is bounded
from above with outward rounding; if the bound is < 1 and G is nonsingular, A is PD.
G is the float proposal rounded to dyadics, so it is exactly representable.
"""
import numpy as np
from fractions import Fraction as F

U = 2.0 ** -53

def gamma(n):
    x = n * U
    return x / (1 - x) * (1 + 4 * U)

def up(x):
    return np.nextafter(x, np.inf)

def pd_fast(M, norms=None):
    n = len(M)
    A = np.array([[M[i][j][0] + 1j * M[i][j][1] for j in range(n)] for i in range(n)], dtype=complex)
    # A must be exactly representable
    if max(abs(M[i][j][0]) for i in range(n) for j in range(n)) >= 2 ** 53 or max(abs(M[i][j][1]) for i in range(n) for j in range(n)) >= 2 ** 53:
        return None
    if norms is None:
        norms = [1] * n
    sc = 1 / np.sqrt(np.array(norms, dtype=float))
    An = A * np.outer(sc, sc)
    try:
        Lc = np.linalg.cholesky(An)
    except np.linalg.LinAlgError:
        return False
    G = np.linalg.inv(Lc).conj().T * sc[:, None]
    if not np.all(np.isfinite(G)):
        return False
    # B = A G
    B = A @ G
    # componentwise magnitude bound for products
    Ar = np.abs(A.real); Ai = np.abs(A.imag)
    Gr = np.abs(G.real); Gi = np.abs(G.imag)
    # (a0+ia1)(g0+ig1): real uses |a0 g0| + |a1 g1|, imag |a0 g1| + |a1 g0|; each sum of 2n terms -> gamma(2n)
    magB_r = Ar @ Gr + Ai @ Gi
    magB_i = Ar @ Gi + Ai @ Gr
    g2 = gamma(2 * n + 2)
    # rounding in forming products is included in gamma(2n) for the sum of 2n real products? each complex product has 2 mult and 1 add; standard bound gamma_{2n} covers it loosely if we enlarge.
    errB_r = up(g2 * up(magB_r) * (1 + 8 * U))
    errB_i = up(g2 * up(magB_i) * (1 + 8 * U))
    # B itself may be rounded; true |B| <= |flB| + err
    # C = G^* B
    C = G.conj().T @ B
    Gc_r = Gr.T; Gc_i = Gi.T
    Babs_r = up(np.abs(B.real) + errB_r)
    Babs_i = up(np.abs(B.imag) + errB_i)
    # error in C from rounding of the product G^* fl(B): gamma(2n) * sum |G| |fl B|
    magC_r = up(Gc_r @ Babs_r + Gc_i @ Babs_i)
    magC_i = up(Gc_r @ Babs_i + Gc_i @ Babs_r)
    errC_r = up(g2 * magC_r * (1 + 8 * U))
    errC_i = up(g2 * magC_i * (1 + 8 * U))
    # propagated error from errB: |G| * errB
    prop_r = up(Gc_r @ errB_r + Gc_i @ errB_i)
    prop_i = up(Gc_r @ errB_i + Gc_i @ errB_r)
    tot_r = up(errC_r + prop_r)
    tot_i = up(errC_i + prop_i)
    Er = np.eye(n) - C.real
    Ei = -C.imag
    # |E| upper
    Eu_r = up(np.abs(Er) + tot_r)
    Eu_i = up(np.abs(Ei) + tot_i)
    fro2 = np.sum(up(up(Eu_r * Eu_r) + up(Eu_i * Eu_i)))
    fro2 = up(fro2 * (1 + gamma(n * n + 2)))
    return bool(fro2 < 1)
