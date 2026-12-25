"""One certificate for all listed cells of a lattice: search it, prove the floor of every cell.

    python3 certify.py prove triangular_0          replay of certificates/triangular_0.npz (a few minutes)
    python3 certify.py search triangular_0         look for the certificate again
"""
import os
import resource
import sys
import time
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction
import relax
import numpy as np
import proof
from cases import CASES
from lattices import *
from reduce import project, reduce, restore
from solve import Solver, floor

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = 2.0**-36


def down(x, digits=7):
    """Decimal text that is not above x."""
    return str(Decimal(float(x)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def tables(case):
    lat = eval(case["cell"])
    return operators(lat, **case["options"], log=lambda *a, **k: None)


def problem(T, case, grids):
    for b in T.blocks:
        b.momenta(grids)
    return relax.Relaxation(T, [Fraction(c) for c in case["couplings"]])


def stored(P, V):
    """Coefficients as they are stored: the row of the identity as matrix elements, whatever the cell."""
    return [v * np.where(np.isin(np.arange(len(v)), b.row), b.size, 1) if b.unit is not None else v for b, v in zip(P.blocks, V)]


def scaled(P, vals):
    return [v / np.where(np.isin(np.arange(len(v)), b.row), b.size, 1) if b.unit is not None else v for b, v in zip(P.blocks, vals)]


def save(path, vals, lam):
    np.savez_compressed(path, lam=lam, grid=GRID, **{f"v{i}": np.rint(v / GRID).astype(np.int64) for i, v in enumerate(vals)})


def load(path):
    data = np.load(path, allow_pickle=False)
    return [data[f"v{i}"] * float(data["grid"]) for i in range(sum(k.startswith("v") for k in data.files))], data["lam"]


def prove(name, log=print, only=None):
    case, o = CASES[name], CASES[name]["options"]
    P = problem(tables(case), case, None)
    vals, lam = load(os.path.join(HERE, "certificates", name + ".npz"))
    ranges = (o["far"], o.get("odd") or o["chiral"], o.get("fives", 0)) if "far" in o else None      # None: this cell only
    if ranges:
        proof.check_ranges(P, *ranges, P.lat.vectors, P.lat.shape, table=True)
    value, paid, rounded = proof.remainder(P, vals, lam)
    trace = proof.traces(P)
    log(f"{name}: value {value:.9f}, remainder costs {paid:.1e}, rounding {rounded:.1e}, traces {[round(t, 1) for t in trace]}", flush=True)
    for cell, (grid, old, best) in case["cells"].items():
        if only and cell not in only:
            continue
        if ranges:
            proof.check_ranges(P, *ranges, *grid)
        else:
            assert np.array_equal(P.lat.vectors, grid[0]) and P.lat.shape == tuple(grid[1])
        worst = [proof.negative_part(b, v, *grid) for b, v in zip(P.blocks, vals)]
        bound = value - 1.001 * (paid + rounded + sum(w * t for (w, _), t in zip(worst, trace))) - 1e-13
        log(f"PROVED {name} {cell} sites: energy per site >= {down(bound)}   before {old}, best energy {best}, "
            f"gap {100 * (best - bound) / abs(best):.2f}%   (least eigenvalues {[f'{l:.1e}' for _, l in worst]})", flush=True)


def search(name, log=print):
    case, start = CASES[name], time.time()
    path = os.path.join(HERE, "certificates", name + ".npz")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    T = tables(case)
    P = reduce(problem(T, case, case["search"]), log)
    S = Solver(P)
    log(name, "blocks", [b.n for b in P.blocks], "momenta", len(P.blocks[0].k), "set up in", round(time.time() - start), "s", flush=True)
    w = None
    for i, (rho, steps) in enumerate(case.get("plan", ((3e-3, 600), (1e-3, 400)))):
        if i:
            S.change(rho)
            w = S.w
        S.rho = rho
        S.run(steps, memory=20, every=100, w=w)
    V, lam = S.polish(*S.result(), case.get("polish", 60))
    log("polished on the search momenta: value", floor(P, V, lam)[1][0], "floor", S.repair(V, lam)[0], round(time.time() - start), "s", flush=True)
    vals, lam = stored(P, V), restore(P, lam)
    save(path, vals, lam)
    del S, P
    refine(name, T, log)


def refine(name, T=None, log=print):
    """Make the certificate positive on the momenta of all listed cells."""
    case, start = CASES[name], time.time()
    path = os.path.join(HERE, "certificates", name + ".npz")
    vals, lam = load(path)
    P = problem(T or tables(case), case, case["fine"])
    V = scaled(P, vals)
    P = reduce(P, log)
    S = Solver(P)
    lam = project(P, lam)
    log("fine momenta", len(P.blocks[0].k), "value at the start", floor(P, V, lam)[1][0], "floor", S.repair(V, lam)[0], flush=True)
    for i in range(case.get("rounds", 4)):
        V, lam = S.polish(V, lam, 15, case.get("margin", 1e-9), memory=10)
        low, value = S.repair(V, lam)[0], floor(P, V, lam)[1][0]
        log("fine momenta: value", value, "floor", low, round(time.time() - start), "s", flush=True)
        if value - low < 1e-6:
            break
    vals = stored(P, V)
    save(path, vals, restore(P, lam))


if __name__ == "__main__":
    for name in sys.argv[2:]:
        {"prove": prove, "search": search, "refine": refine}[sys.argv[1]](name)
        print("peak memory", round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2), "GB", flush=True)
