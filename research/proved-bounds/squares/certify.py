"""Finds certificates for one lattice at several couplings and proves each floor.

    python3 certify.py square 10 1/2 12/25 9/20        J1 = 1 and these J2
    python3 certify.py shastry 12 7/10 4/5             dimer coupling 1 and these J
    python3 certify.py polish square 10 1/2            improve stored certificates
"""
import os
import sys
import time
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction
import relax
import numpy as np
import proof
import solve

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = 2.0**-30
COLD = ((3e-2, 250), (1e-2, 300), (3e-3, 300), (1e-3, 200))
WARM = ((1e-2, 200), (3e-3, 300), (1e-3, 200))
POLISH = 300


def problem(kind, L, value, log=print, **choice):
    value = Fraction(value)
    lat, couplings = {"square": lambda: (relax.square(L), (Fraction(1), value)),
                      "shastry": lambda: (relax.shastry(L), (value, Fraction(1))),
                      "shuriken": lambda: (relax.shuriken(L), (value,))}[kind]()
    return relax.standard(lat, couplings, log=log, **choice)


def pack(path, Z, lam):
    rows = [np.rint((z + z.T)[np.tril_indices(len(z))] / (2 * GRID)).astype(np.int32) for Zb in Z for z in Zb]
    np.savez_compressed(path, z=np.concatenate(rows), lam=lam, grid=GRID)


def unpack(path, P):
    data = np.load(path, allow_pickle=False)
    z, i, Z = data["z"] * float(data["grid"]), 0, []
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


def down(x, digits=9):
    """Decimal text that is not above x."""
    return str((Decimal(float(x))).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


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
    log(f"{name(kind, L, value)} proved {down(bound)} "
        + " ".join(f"{k} {v:.2e}" for k, v in parts.items() if k != "value"), flush=True)
    return bound


if __name__ == "__main__":
    again = sys.argv[1] == "polish"
    if again:
        del sys.argv[1]
    kind, L = sys.argv[1], int(sys.argv[2])
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    w = None
    for value in sys.argv[3:]:
        start = time.time()
        P = problem(kind, L, value, log=lambda *a, **k: None)
        S = solve.Solver(P)
        print(name(kind, L, value), len(P.keys), "moments, set up in", round(time.time() - start), "s", flush=True)
        path = os.path.join(HERE, "certificates", name(kind, L, value) + ".npz")
        if again:
            pack(path, *S.polish(*unpack(path, P), POLISH))
            replay(kind, L, value, solver=S)
            del P, S
            continue
        plan = COLD if w is None else WARM
        for i, (rho, steps) in enumerate(plan):
            if i:
                S.change(rho)
                w = S.w
            S.rho = rho
            S.run(steps, memory=20, every=steps, w=w)
        s = S.s, S.u
        pack(path, *S.polish(*S.result(), POLISH))
        S.s, S.u = s
        replay(kind, L, value, solver=S)
        S.change(WARM[0][0])
        w = S.w
        del P, S, s        # free the factors before the next coupling is set up
        print("time", round(time.time() - start), "s", flush=True)
