"""Finds certificates for one lattice at several couplings and proves each floor.

    python3 certify.py square 10 1/2 12/25 9/20        J1 = 1 and these J2
    python3 certify.py shastry 12 7/10 4/5             dimer coupling 1 and these J
"""
import os
import sys
import time
from fractions import Fraction
import relax
import numpy as np
import proof
import solve

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = 2.0**-28
COLD = ((1e-1, 150), (3e-2, 200), (1e-2, 300), (3e-3, 300), (1e-3, 450))
WARM = ((1e-2, 200), (3e-3, 300), (1e-3, 450))


def problem(kind, L, value, log=print, **choice):
    value = Fraction(value)
    lat, couplings = {"square": lambda: (relax.square(L), (Fraction(1), value)),
                      "shastry": lambda: (relax.shastry(L), (value, Fraction(1))),
                      "shuriken": lambda: (relax.shuriken(L), (value,))}[kind]()
    return relax.standard(lat, couplings, log=log, **choice)


def pack(path, Z, lam):
    rows = [np.rint((z + z.T)[np.tril_indices(len(z))] / (2 * GRID)).astype(np.int32) for Zb in Z for z in Zb]
    np.savez_compressed(path, z=np.concatenate(rows), lam=lam)


def unpack(path, P):
    data = np.load(path, allow_pickle=False)
    z, i, Z = data["z"] * GRID, 0, []
    for b in P.blocks:
        Z.append([])
        for _ in b.k:
            m = np.zeros((b.n, b.n))
            t = np.tril_indices(b.n)
            m[t] = z[i:i + len(t[0])]
            i += len(t[0])
            Z[-1].append(m + np.tril(m, -1).T)
    assert i == len(z)
    return Z, data["lam"]


def name(kind, L, value):
    v = Fraction(value)
    return f"{kind}{L}_{v.numerator}-{v.denominator}"


def replay(kind, L, value, log=print, solver=None, **choice):
    """Everything the proof needs: rebuild the tables, tidy the stored matrices, bound all errors."""
    P = solver.P if solver else problem(kind, L, value, log=lambda *a, **k: None, **choice)
    S = solver or solve.Solver(P)
    Z, lam = unpack(os.path.join(HERE, "certificates", name(kind, L, value) + ".npz"), P)
    _, Z, lam = S.repair(Z, lam)
    bound, parts = proof.prove(P, Z, lam)
    log(f"{name(kind, L, value)} proved {bound:.9f} "
        + " ".join(f"{k} {v:.2e}" for k, v in parts.items() if k != "value"), flush=True)
    return bound


if __name__ == "__main__":
    kind, L = sys.argv[1], int(sys.argv[2])
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    w = None
    for value in sys.argv[3:]:
        start = time.time()
        P = problem(kind, L, value, log=lambda *a, **k: None)
        S = solve.Solver(P)
        print(name(kind, L, value), len(P.keys), "moments, set up in", round(time.time() - start), "s", flush=True)
        plan = COLD if w is None else WARM
        for i, (rho, steps) in enumerate(plan):
            if i:
                S.change(rho)
                w = S.w
            S.rho = rho
            S.run(steps, memory=20, every=steps, w=w)
        Z, lam = S.result()
        pack(os.path.join(HERE, "certificates", name(kind, L, value) + ".npz"), Z, lam)
        replay(kind, L, value, solver=S)
        S.change(WARM[0][0])
        w = S.w
        print("time", round(time.time() - start), "s", flush=True)
