"""The stronger operator set of /tmp/newsq2 on small cells, against exact energies: a floor above the exact energy would show an error.

    python3 small.py <copy of newsq2> 4 0,1/2,3/5 0.2       side, couplings, share of the author's number of search steps
Exact energies: 4 x 4 by my own diagonalisation; 6 x 6 from the literature (J2 = 0: -0.678872, J2 = 1/2: -0.503810 per site)."""
import sys
sys.dont_write_bytecode = True
from fractions import Fraction
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
folder, L, values, share = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(","), float(sys.argv[4])
sys.path.insert(0, folder)
import certify, proof, solve
from reduce import restore


def exact(j2):
    if L == 6:
        return {0: -0.678872, 0.5: -0.503810}.get(j2)
    st = np.arange(1 << 16); H = []
    for x in range(4):
        for y in range(4):
            for dx, dy, j in ((1, 0, 1), (0, 1, 1), (1, 1, j2), (1, 3, j2)):
                a, b = x * 4 + y, (x + dx) % 4 * 4 + (y + dy) % 4
                H.append((np.where(((st >> a) ^ (st >> b)) & 1, st ^ (1 << a | 1 << b), st), j))
    f = lambda v: sum(j * (v.ravel()[q] / 2 - v.ravel() / 4) for q, j in H)
    return eigsh(LinearOperator((1 << 16,) * 2, matvec=f, dtype=float), k=1, which="SA")[0][0] / 16


w = None
for v in values:
    P = certify.problem("square", L, v); S = solve.Solver(P); quiet = lambda *a, **k: None
    for i, (rho, steps) in enumerate(certify.COLD):
        if i:
            S.change(rho); w = S.w
        S.rho = rho
        n = max(20, int(steps * share)); S.run(n, memory=20, every=n, w=w if i else None, log=quiet)
    Z, lam = S.polish(*S.result(), int(certify.POLISH * share))
    _, Z, lam = S.repair(Z, lam)
    low, parts = proof.prove(P, Z, restore(P, lam))
    e = exact(float(Fraction(v)))
    print(f"{L} x {L}, J2 = {v}: floor {low:.9f}  exact {e}  {'BELOW, fine' if e is None or low <= e + 1e-6 else '<<<<<< ABOVE THE EXACT ENERGY'}", flush=True)
    del P, S
