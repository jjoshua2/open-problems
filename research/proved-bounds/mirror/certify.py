"""Finds certificates for one lattice at several couplings and proves each floor.

    python3 certify.py square 10 1/2 12/25 9/20        J1 = 1 and these J2
    python3 certify.py polish square 10 1/2            improve stored certificates
"""
import functools
import os
import sys
import time
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction
import relax
import numpy as np
import proof
import solve
from mirror import mirrors
from reduce import project, reduce, restore

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = 2.0**-30
COLD = ((3e-2, 250), (1e-2, 400), (3e-3, 500), (1e-3, 600))
WARM = ((1e-2, 200), (3e-3, 400), (1e-3, 600))
POLISH = 400


@functools.lru_cache(maxsize=1)
def tables(kind, L, small=False):
    """small: a few operators only, for quick tests."""
    choice = dict(triples=2, fours=relax.FOURS[:1], odd=4, fives=2) if small else {}
    return relax.wide({"square": relax.square}[kind](L), log=lambda *a, **k: None, **choice)


def problem(kind, L, value, log=lambda *a, **k: None, full=False, choose=None, small=False):
    """full: keep all moments as variables."""
    P = relax.Relaxation(tables(kind, L, small), (Fraction(1), Fraction(value)))
    P.add(mirrors(P, choose))
    return P if full else reduce(P, log)


def pack(path, P, Z, lam):
    rows = [np.rint((z + z.T)[np.tril_indices(len(z))] / (2 * GRID)).astype(np.int64) for Zb in Z for z in Zb]
    lam = lam if P.combine is None else P.combine.T @ lam
    np.savez_compressed(path, z=np.concatenate(rows), lam=lam, grid=GRID)


def unpack(path, P):
    data = np.load(path, allow_pickle=False)
    z, i, Z = data["z"] * float(data["grid"]), 0, []
    for b in P.families:
        Z.append([])
        for W in b.real:
            m = np.zeros((W.shape[1],) * 2)
            t = np.tril_indices(len(m))
            m[t] = z[i:i + len(t[0])]
            i += len(t[0])
            Z[-1].append(m + np.tril(m, -1).T)
    assert i == len(z)
    return Z, project(P, data["lam"])


def down(x, digits=9):
    """Decimal text that is not above x."""
    return str((Decimal(float(x))).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def name(kind, L, value):
    v = Fraction(value)
    return f"{kind}{L}_{v.numerator}-{v.denominator}"


def replay(kind, L, value, log=print, solver=None):
    """Everything the proof needs: rebuild the tables, tidy the stored matrices, bound all errors."""
    P = solver.P if solver else problem(kind, L, value)
    S = solver or solve.Solver(P)
    Z, lam = unpack(os.path.join(HERE, "certificates", name(kind, L, value) + ".npz"), P)
    _, Z, lam = S.repair(Z, lam)
    bound, parts = proof.prove(P, Z, restore(P, lam))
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
        P = problem(kind, L, value)
        S = solve.Solver(P)
        print(name(kind, L, value), len(P.big["keys"]), "moments,", len(P.keys), "variables, set up in",
              round(time.time() - start), "s", flush=True)
        path = os.path.join(HERE, "certificates", name(kind, L, value) + ".npz")
        if again:
            pack(path, P, *S.polish(*unpack(path, P), POLISH))
        else:
            for i, (rho, steps) in enumerate(COLD if w is None else WARM):
                if i:
                    S.change(rho)
                    w = S.w
                S.rho = rho
                S.run(steps, memory=20, every=steps, w=w)
            pack(path, P, *S.polish(*S.result(), POLISH))
            S.change(WARM[0][0])
            w = S.w
        replay(kind, L, value, solver=S)
        del P, S        # free the factors before the next coupling is set up
        print("time", round(time.time() - start), "s", flush=True)
