"""Finds certificates for one periodic cell at several fields and proves each floor.

    python3 certify.py 8x8pp 3 3.05 3.1            W x P sites, p = ring, o = open, then the fields h
    python3 certify.py 8x8pp from=3.05 3 2.9       start from the stored certificate at 3.05
    python3 certify.py replay                      checks every stored certificate again
"""
import copy
import functools
import glob
import json
import os
import re
import sys
import time
from decimal import ROUND_FLOOR, Decimal
import relax
import numpy as np
import proof
import solve
from reduce import project, reduce, restore

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = 2.0**-32
COLD = ((1e-3, 60), (3e-4, 100), (1e-4, 80))
WARM = ((3e-4, 60), (1e-4, 100))
POLISH = 30


@functools.lru_cache(maxsize=1)
def tables(cell):
    W, P, a, b = re.fullmatch(r"(\d+)x(\d+)([po])([po])", cell).groups()
    return relax.chosen(relax.Lattice(int(W), int(P), (a == "p", b == "p")), log=lambda *a, **k: None)


def problem(cell, h, scales=None, log=lambda *a, **k: None):
    return reduce(relax.Relaxation(tables(cell), float(h), scales), log)


def path(cell, h):
    return os.path.join(HERE, "certificates", f"{cell}_{h}.npz")


def pack(cell, h, P, Z, lam):
    rows = [np.rint((z + z.T)[np.tril_indices(len(z))] / (2 * GRID)).astype(np.int64) for Zb in Z for z in Zb]
    lam = lam if P.combine is None else P.combine.T @ lam
    np.savez_compressed(path(cell, h), z=np.concatenate(rows), lam=lam, grid=GRID, scales=np.concatenate([b.scale for b in P.blocks]), h=str(h), cell=cell)


def unpack(cell, h, whole=False):
    """The problem with the stored scales, the matrices and the multipliers. whole: the original problem, for the proof."""
    data = np.load(path(cell, h), allow_pickle=False)
    assert str(data["h"]) == str(h) and str(data["cell"]) == cell
    cut = np.cumsum([b.n for b in tables(cell).blocks])
    scales = np.split(data["scales"], cut[:-1])
    P = relax.Relaxation(tables(cell), float(h), scales) if whole else problem(cell, h, scales)
    z, i, Z = data["z"] * float(data["grid"]), 0, []
    for b in P.blocks:
        Z.append([])
        for W in b.real:
            n = W.shape[1]
            m, t = np.zeros((n, n)), np.tril_indices(n)
            m[t] = z[i:i + len(t[0])]
            i += len(t[0])
            Z[-1].append(m + np.tril(m, -1).T)
    assert i == len(z)
    lam = data["lam"].astype(float)
    return P, Z, lam if whole else project(P, lam)


def down(x, digits=8):
    """Decimal text that is not above x."""
    return str(Decimal(float(x)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def tidy(P, Z, lam, rounds=5):
    """Repairs in a row; keeps the one with the best floor in the original problem."""
    S, best = solve.Solver(P), None
    for i in range(rounds + 1):
        if i:
            _, Z, lam = S.repair(Z, lam)
        whole = copy.copy(P)                      # the original problem with all moments
        low = solve.floor(whole, lifted(Z), restore(whole, lam))[0]
        if best is None or low > best[0]:
            best = low, Z, lam
    return best


def lifted(Z):
    """Adds what a matrix lacks to be positive after rounding to the grid."""
    out = []
    for Zb in Z:
        out.append([])
        for z in Zb:
            z = (z + z.T) / 2
            out[-1].append(z + max(2e-12 - np.linalg.eigvalsh(z)[0], 0) * np.eye(len(z)))
    return out


def replay(cell, h, log=print):
    """The whole proof: rebuild the tables, read the matrices and multipliers, bound all errors. No solver is involved."""
    P, Z, lam = unpack(cell, h, whole=True)
    bound, parts = proof.prove(P, lifted(Z), lam)
    log(f"{cell} h {h} proved {down(bound)} " + " ".join(f"{k} {v:.2e}" for k, v in parts.items() if k != "value"), flush=True)
    return bound


def store(cell, h, bound):
    name = os.path.join(HERE, "certificates", "floors.json")
    floors = json.load(open(name)) if os.path.exists(name) else {}
    floors.setdefault(cell, {})[h] = down(bound)
    json.dump(floors, open(name, "w"), indent=1, sort_keys=True)


if __name__ == "__main__":
    if sys.argv[1] == "replay":
        for f in sorted(glob.glob(os.path.join(HERE, "certificates", "*.npz"))):
            cell, h = os.path.basename(f)[:-4].split("_")
            known = json.load(open(os.path.join(HERE, "certificates", "floors.json")))[cell][h]
            if not replay(cell, h) >= float(known) - 1e-8:
                sys.exit(f"{cell} {h}: below the stored floor {known}")
        sys.exit()
    cell = sys.argv[1]
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    w = scales = None
    fields = sys.argv[2:]
    if fields[0].startswith("from="):
        P, Z, _ = unpack(cell, fields.pop(0)[5:])
        scales = [b.scale for b in P.blocks]
        w = np.concatenate([z.ravel() for Zb in Z for z in Zb]) / -WARM[0][0]
        del P, Z
    for h in fields:
        start = time.time()
        clock = lambda: f"{time.time() - start:.0f}s"
        P = problem(cell, h, scales)
        scales = [b.scale for b in P.blocks]
        S = solve.Solver(P)
        print(cell, h, [b.n for b in P.blocks], len(P.big["keys"]), "moments,", len(P.keys), "variables, set up", clock(), flush=True)
        for i, (rho, steps) in enumerate(COLD if w is None else WARM):
            if i:
                S.change(rho)
                w = S.w
            S.rho = rho
            S.run(steps, memory=20, every=steps // 2, w=w)
        Z, lam = S.result()
        S.change(WARM[0][0])
        w = S.w
        Z, lam = S.polish(Z, lam, POLISH)
        del S
        low, Z, lam = tidy(P, Z, lam)
        print("polished", low, clock(), flush=True)
        pack(cell, h, P, Z, lam)
        del P
        store(cell, h, replay(cell, h))
        print("time", clock(), flush=True)
