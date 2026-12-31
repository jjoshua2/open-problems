"""Finds certificates for open squares and strips and proves each floor (energy per site).

    python3 certify.py strip 4x8 0 1/5 1/2        open width 4, ring of 8, J1 = 1 and these J2
    python3 certify.py square 8x8 4/5             all four edges open
    python3 certify.py more square 8x8 4/5        continue from stored certificates and replace them
"""
import functools
import json
import os
import sys
import time
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction
import cells
import relax
import numpy as np
import proof
import solve
from reduce import project, reduce, restore

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = 2.0**-30
# Penalty (times the sites per element of the abelian group) and number of steps, for the first coupling and for
# later ones, which start from the one before.
COLD = ((6e-2, 100), (2e-2, 100), (6e-3, 120), (2e-3, 120))
WARM = ((2e-2, 60), (6e-3, 100), (2e-3, 150))
MORE = ((6e-3, 100), (2e-3, 150), (6e-4, 150))
POLISH = 60
# Operators of each kind of cell (see relax.tables).
CHOICE = {"strip": dict(fours=relax.FOURS[:1]),
          "square": dict(pairs=5, triples=((1, 1, 2), (2, 2, 4)), fours=relax.FOURS[:1], spin2=5, ground=2, swirl=0, link=5, fives=4),
          "square12x12": dict(pairs=4, triples=((1, 1, 2), (2, 2, 4)), fours=(), spin2=2, ground=2, swirl=0, link=4, fives=2)}


def cell(kind, size):
    a, b = map(int, size.split("x"))
    assert kind == "strip" or a == b
    return cells.strip(a, b) if kind == "strip" else cells.square(a)


@functools.lru_cache(maxsize=1)
def tables(kind, size):
    return relax.tables(cell(kind, size), **CHOICE.get(kind + size, CHOICE[kind]), log=lambda *a, **k: None)


def problem(kind, size, value, log=lambda *a, **k: None):
    return reduce(relax.Relaxation(tables(kind, size), (Fraction(1), Fraction(value))), log)


def pack(path, P, Z, lam):
    z = np.concatenate([(z + z.T)[np.tril_indices(len(z))] / 2 for Zb in Z for z in Zb])
    grid = GRID * 2.0**max(0, np.ceil(np.log2(abs(z).max())))        # so that every number fits in 32 bits
    lam = lam if P.combine is None else P.combine.T @ lam
    np.savez_compressed(path, z=np.rint(z / grid).astype(np.int32), lam=lam, grid=grid)


def unpack(path, P):
    data = np.load(path, allow_pickle=False)
    z, i, Z = data["z"] * float(data["grid"]), 0, []
    for b in P.blocks:
        Z.append([])
        for n in b.size:
            m = np.zeros((n, n))
            t = np.tril_indices(n)
            m[t] = z[i:i + len(t[0])]
            i += len(t[0])
            Z[-1].append(m + np.tril(m, -1).T)
    assert i == len(z)
    return Z, project(P, data["lam"])


def down(x, digits=9):
    """Decimal text that is not above x."""
    return str((Decimal(float(x))).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def name(kind, size, value):
    v = Fraction(value)
    return f"{kind}{size}_{v.numerator}-{v.denominator}"


def path(kind, size, value):
    return os.path.join(HERE, "certificates", name(kind, size, value) + ".npz")


def replay(kind, size, value, log=print, solver=None):
    """Everything the proof needs: rebuild the tables, tidy the stored matrices, bound all errors."""
    P = solver.P if solver else problem(kind, size, value)
    S = solver or solve.Solver(P)
    Z, lam = unpack(path(kind, size, value), P)
    _, Z, lam = S.repair(Z, lam)
    bound, parts = proof.prove(P, Z, restore(P, lam))
    log(f"{name(kind, size, value)} proved {down(bound)} per site, "
        + " ".join(f"{k} {v:.2e}" for k, v in parts.items() if k != "value"), flush=True)
    return bound


def record(kind, size, value, bound):
    """Keeps the proved floor of every stored certificate in one file."""
    file = os.path.join(HERE, "certificates", "floors.json")
    out = json.load(open(file)) if os.path.exists(file) else {}
    out[name(kind, size, value)] = down(bound)
    json.dump(out, open(file, "w"), indent=1, sort_keys=True)


if __name__ == "__main__":
    more = sys.argv[1] == "more"
    if more:
        del sys.argv[1]
    kind, size = sys.argv[1:3]
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    w = None
    for value in sys.argv[3:]:
        start = time.time()
        P = problem(kind, size, value)
        S = solve.Solver(P)
        print(name(kind, size, value), len(P.big["keys"]), "moments,", len(P.keys), "variables, blocks",
              [max(b.size) for b in P.blocks], "set up in", round(time.time() - start), "s", flush=True)
        if more:
            Z, _ = unpack(path(kind, size, value), P)
            w = -S.flat(Z) * P.lat.nb / MORE[0][0]
        for i, (rho, steps) in enumerate(MORE if more else COLD if w is None else WARM):
            rho /= P.lat.nb
            if i:
                S.change(rho)
                w = S.w
            S.rho = rho
            S.run(steps, memory=20, every=steps, w=w)
        pack(path(kind, size, value), P, *S.polish(*S.result(), POLISH))
        S.change(WARM[0][0] / P.lat.nb)
        w = S.w
        record(kind, size, value, replay(kind, size, value, solver=S))
        del P, S        # free the factors before the next coupling is set up
        print("time", round(time.time() - start), "s", flush=True)
