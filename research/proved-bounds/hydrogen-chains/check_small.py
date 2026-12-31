"""Checks against exact states of small chains (full configuration interaction by pyscf), 1 minute.

1. H10 in STO-6G at 1.8 bohr: the published energy -5.42438538 with the integrals of model.py.
2. The tables of model.py: moments of the exact 6-atom state give its energy, satisfy all equalities and make all matrices positive.
3. Floors of 4, 6 and 8 atoms, found by the same search and proof as the certificates, lie below the exact energies of all spin sectors."""
import certify
import model
import numpy as np
import proof
import solve
from pyscf import fci

quiet = lambda *a, **k: None


def exact(n, up, e0, h, eri):
    return fci.direct_spin1.kernel(h, eri, n, (up, n - up), ecore=e0, conv_tol=1e-11, max_cycle=300)


N, e0, h, eri, _ = model.integrals("chain_10_O_R1.8_sto6g")
e = exact(10, 5, e0, h, eri)[0]
print(f"H10, R = 1.8, STO-6G: full CI {e:.8f}, published -5.42438538", flush=True)
assert abs(e + 5.42438538) < 1e-8

N, e0, h, eri, (image, odd) = model.integrals("chain_6_O_R1.8_sto6g")
P = model.Relaxation(N, e0, h, eri, image, odd, (4, 7), quiet)
e, state = exact(6, 3, e0, h, eri)
one, two = fci.direct_spin1.make_rdm12(state, 6, (3, 3))
y = np.zeros(P.moments.count); y[0] = 1; y[P.moments.two] = one; y[P.moments.four] = two
M = solve.Solver.pieces(P.A @ y, P.size)
wrong = max(abs(P.c @ y - e), abs(P.B @ y).max(), abs(y[P.moments.four] - two).max(), max(abs(m - m.T).max() for m in M))
low = {l: np.linalg.eigvalsh(m)[0] for l, m in zip(P.labels, M)}
print(f"6 atoms: energy, equalities and symmetry of the tables hold to {wrong:.1e}; least eigenvalue of all {len(M)} matrices {min(low.values()):.1e}", flush=True)
assert wrong < 1e-9 and min(low.values()) > -1e-9

for n in (4, 6, 8):
    for R in ("1", "1.8", "2.8"):
        name = f"chain_{n}_O_R{R}_sto6g"
        N, e0, h, eri, (image, odd) = model.integrals(name)
        E = [exact(n, up, e0, h, eri)[0] for up in range(n // 2, n + 1)]
        row = []
        for window in (None, (4, 4), (4, 7)):
            P = model.Relaxation(N, e0, h, eri, image, odd, window, quiet)
            S = solve.Solver(P, .3)
            S.run(200, log=quiet); S.change(.1); z, lam = S.run(200, w=S.w, log=quiet)
            best = -np.inf
            for _ in range(3):
                z, lam = S.polish(z, lam, 10)
                best = max(best, proof.floor(N, e0, h, eri, *P.whole(S.split(S.positive(z))), **certify.lists(P.blocks)))
            row.append(best)
        assert max(row) < min(E)
        print(f"{name}: exact {min(E):.6f}, lowest with S_z = 1 {E[1]:.6f}; floors: pairs only {row[0]:.6f}, triples [4, 4] {row[1]:.6f}, "
              f"[4, 7] {row[2]:.6f}, {100 * (min(E) - row[2]) / abs(min(E)):.3f}% below", flush=True)
