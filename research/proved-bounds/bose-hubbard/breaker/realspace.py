"""Positivity without momenta: the whole matrix of a block on the 8 x 8 torus, F[(i, x), (j, y)] = Z_ij(y - x), bordered by the constant.
Sum_ijr Z_ijr <O_i(0)' O_j(r)> (+ constant terms) = (1/64) sum F <O O>, so F >= 0 is all that is needed.

    python3 realspace.py L8_U16.8 2 0        cell, blocks
"""
import itertools, sys
import numpy as np
from own import load
cell = sys.argv[1]
d, info, ops = load(cell)
L = info["L"]
at = np.array(list(itertools.product(range(L), repeat=2)))
diff = (at[None] - at[:, None]) % L                          # y - x
for a in map(int, sys.argv[2:]):
    Z = d[f"Z{a}"]
    n = len(Z)
    F = Z[:, :, diff[..., 0], diff[..., 1]].transpose(0, 2, 1, 3).reshape(n * L * L, n * L * L)
    if info["one"] == a:
        side = np.repeat(d["side"], L * L)
        F = np.block([[d["corner"][None], side[None]], [side[:, None], F]])
    print(cell, "block", a, "size", len(F), "asymmetry", abs(F - F.T).max(), "least eigenvalue", np.linalg.eigvalsh(F)[0], flush=True)
