"""Searches small certificates (sites in boxes of 3 by 3) and compares their floors with exact energies of small cells.

    python3 tests/check_small.py

This tests the whole chain, including rectangles, antiperiodic directions and densities the search has not seen.
"""
import itertools
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import certify
import proof
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

CELLS = [((3, 4, False), 4), ((3, 4, True), 4), ((4, 3, True), 4), ((3, 4, True), 3), ((4, 4, False), 3), ((4, 4, True), 3), ((3, 3, False), 3)]


def exact(cell, n, U, tp):
    """Lowest energy per site with n electrons of each spin."""
    (a, b), anti = cell[:2], cell[2]
    v = a * b
    states = [sum(1 << i for i in c) for c in itertools.combinations(range(v), n)]
    at = {s: i for i, s in enumerate(states)}
    rows, cols, vals = [], [], []
    for x, y in itertools.product(range(a), range(b)):
        for dx, dy, t in (1, 0, 1.0), (0, 1, 1.0), (1, 1, tp), (1, -1, tp):
            q = y + dy
            i, j = x * b + y, (x + dx) % a * b + q % b
            t = -t if anti and not 0 <= q < b else t
            for s in states:
                for p, r in (i, j), (j, i):
                    if t and s >> r & 1 and not s >> p & 1:
                        between = s & ((1 << max(p, r)) - (2 << min(p, r)))
                        rows.append(at[s ^ 1 << r ^ 1 << p]); cols.append(at[s]); vals.append(-t * (-1)**bin(between).count("1"))
    T = sp.csr_matrix((vals, (rows, cols)), shape=(len(states),) * 2)
    double = np.array([[bin(s & r).count("1") for r in states] for s in states], dtype=float)
    H = sp.kron(T, sp.identity(len(states))) + sp.kron(sp.identity(len(states)), T) + U * sp.diags(double.ravel())
    return sla.eigsh(H.tocsr(), k=1, which="SA", tol=1e-10)[0][0] / v


if __name__ == "__main__":
    for U, tp in (8.0, 0.0), (4.0, -0.3):
        q = dict(certify.DEFAULT, U=U, tp=tp, density=0.7, grid=7, odd=[3, 3, 3, 3, 3], even=[3, 3, 3, 3, 3], cubic=1, quartic=1, pairs=2,
                 wide=dict(screen=2, triple=4, five=1, full=1, triangle=[(1, 1, 2), (1, 2, 1)]))
        certify.search(q, "small", log=certify.silent)
        C = proof.Certificate(*certify.load("small"))
        os.remove(certify.path("small"))
        for f in "small", "fine_small":
            os.remove(certify.state(f))
        for cell, n in CELLS:
            floor, energy = C.floor(cell, 2 * n / (cell[0] * cell[1]))[0], exact(cell, n, U, tp)
            print(f"U={U} t'={tp} {cell[0]}x{cell[1]}{' antiperiodic' if cell[2] else ''} {n}+{n}: floor {floor:.6f} exact {energy:.6f}", flush=True)
            assert floor <= energy
