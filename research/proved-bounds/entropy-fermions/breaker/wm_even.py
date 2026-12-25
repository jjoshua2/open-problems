"""Weak monotonicity S(Ac) - S(A) + S(cB) - S(B) >= 0 for electrons, with marginals defined by mean values alone:
rho_R[a, b] = <E_ba>, E_ba = C'_b |empty><empty| C_a on the sites of R (products of c, c' of the whole system as Jordan-Wigner matrices; no reordering, no signs by hand).
Random even states (electron number not fixed, complex, also mixtures and nearly pure ones), sites of A, c, B scattered; also with doubly occupied sites removed (t-J)."""
import itertools
import numpy as np, scipy.sparse as sp
from functools import reduce
rng = np.random.default_rng(11); n = 5; m = 2 * n; Z, a, I = sp.diags([1., -1.]).tocsr(), sp.csr_matrix([[0, 1.], [0, 0]]), sp.identity(2, format="csr")
c = [reduce(lambda x, y: sp.kron(x, y, format="csr"), [Z] * k + [a] + [I] * (m - k - 1)) for k in range(m)]; one = sp.identity(2 ** m, format="csr")
N = sum((x.T @ x) for x in c).diagonal(); double = sum(c[2 * i].T @ c[2 * i] @ c[2 * i + 1].T @ c[2 * i + 1] for i in range(n)).diagonal()

def rho(R, psis, tj):
    modes = [2 * i + s for i in R for s in (0, 1)]; empty = reduce(lambda x, y: x @ y, [one - c[k].T @ c[k] for k in modes]); out = 0.
    occ = [o for o in itertools.product((0, 1), repeat=len(modes)) if not tj or all(o[2 * i] * o[2 * i + 1] == 0 for i in range(len(R)))]
    for p, psi in psis:
        v = []
        for o in occ:
            x = psi
            for k, y in zip(modes, o):                                        # C_a = (c'_1 c'_2 ..)^dagger = .. c_2 c_1: c_1 acts first
                if y: x = c[k] @ x
            v.append(empty @ x)
        v = np.array(v); out = out + p * (v @ v.conj().T)
    odd = np.array([sum(o) % 2 for o in occ]); assert abs(out[np.ix_(odd == 1, odd == 0)]).max() < 1e-12      # odd operators have no mean
    return out
def S(r): w = np.linalg.eigvalsh(r); assert abs(w.sum() - 1) < 1e-10; w = w[w > 1e-14]; return -(w * np.log(w)).sum()
low = {}; low_bad = 9.
for trial in range(120):
    tj = trial % 2 == 1; mask = (N % 2 == 0) & ((double == 0) | (not tj)); k = 1 + trial % 3; psis = []
    for p in rng.dirichlet(np.ones(k)):
        v = (rng.normal(size=2 ** m) + 1j * rng.normal(size=2 ** m)) * mask * np.exp(rng.normal(size=2 ** m) * (trial % 5)); psis.append((p, v / np.linalg.norm(v)))
    o = [int(x) for x in rng.permutation(n)]; A, x, B = o[:2], o[2:3], o[3:]
    g = S(rho(A + x, psis, tj)) - S(rho(A, psis, tj)) + S(rho(x + B, psis, tj)) - S(rho(B, psis, tj)); low[tj, k] = min(low.get((tj, k), 9.), g)
    B2 = [A[0], B[0]]; low_bad = min(low_bad, S(rho(A + x, psis, tj)) - S(rho(A, psis, tj)) + S(rho(x + B2, psis, tj)) - S(rho(B2, psis, tj)))
print("120 random even states on 5 sites; least value of the sum (t-J?, number of pure states mixed):", {k: round(float(v), 10) for k, v in low.items()}); print("with B overlapping A: least value", round(float(low_bad), 4))
