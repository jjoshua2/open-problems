"""Finds certificates and proves the floors.

    python3 certify.py wide 8,16.8 8,17 10,16      operator set, then cells as L,U

A new certificate replaces a stored one only if it proves more. replay.py proves the stored ones again.
"""
import json
import os
import sys
import time
from decimal import ROUND_FLOOR, Decimal
import relax                    # sets the number of threads before numpy is loaded
import numpy as np
import operators
import proof
from solve import Solver

HERE = os.path.dirname(os.path.abspath(__file__))
SETS = {"bond": dict(top=2, dressed=1, two=1, pairs=1, density=1, double=1, wrap=True),
        "wide": dict(top=2, dressed=3, two=1, pairs=1, density=1, double=1, wrap=True)}
# penalty and steps of the search; rounds and steps of the refinement; how much smaller U is in the search
LONG = ((1, 150), (0.3, 300), (0.1, 150), (0.03, 150), (0.01, 100)), (3, 60), 0.004
LARGE = ((1, 150), (0.3, 300), (0.1, 150), (0.03, 120), (0.01, 80)), (3, 50), 0.012      # for L above 12


def down(x, digits=6):
    """Decimal text that is not above x."""
    return str(Decimal(float(x)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def quiet(*a, **k):
    pass


def replay(path, log=print):
    data = np.load(path, allow_pickle=False)
    meta = json.loads(str(data["meta"]))
    T = operators.build(meta["L"], **meta["operators"], log=quiet)
    bound, parts = proof.prove(T, meta["U"], [data[f"z{i}"] for i in range(len(T.blocks))], data["lam"], data["tau"])
    log(f"{os.path.basename(path)[:-4]}: E/N >= {down(bound)}   " + " ".join(f"{k} {v:.2e}" for k, v in parts.items()), flush=True)
    return bound


def search(L, U, name):
    """The search runs at a slightly smaller U. The spare interaction energy then pays for small errors (proof.payment)."""
    schedule, refine, spare = LONG if L <= 12 else LARGE
    T = operators.build(L, **SETS[name], log=quiet)
    P = relax.Problem(T, U - spare, operators.guess(T.A, U))
    true = relax.Problem(T, U)
    S = Solver(P, schedule[0][0], lambda r: proof.payment(T.A, T.keys, r + true.c - P.c))
    print(f"U={U:g} L={L} {name}: {S.m} moments, {S.e} equalities, factor {S.lu.L.nnz}, blocks {[b.n for b in T.blocks]}", flush=True)
    for i, (rho, steps) in enumerate(schedule):
        if i:
            S.change(rho)
        S.run(steps, every=steps)
    low, zeta, lam, tau, lifts = S.refine(*S.result(), *refine)
    print("refined", low, "lifts", " ".join(f"{x:.0e}" for x in lifts), flush=True)
    # store the certificate for operators without scale factors
    zeta = [z * f for z, f in zip(zeta, P.factor)]
    tau = tau[:P.sums.shape[0]] * P.sums_factor
    path = os.path.join(HERE, "certificates", f"L{L}_U{U:g}.npz")
    if not os.path.exists(path) or replay(path, quiet) < low:       # keep the better one
        np.savez_compressed(path, lam=lam, tau=tau, meta=json.dumps(dict(U=U, L=L, operators=SETS[name])), **{f"z{i}": z for i, z in enumerate(zeta)})
    return replay(path)


if __name__ == "__main__":
    for cell in sys.argv[2:]:
        start = time.time()
        L, U = cell.split(",")
        search(int(L), float(U), sys.argv[1])
        print("time", round(time.time() - start), "s", flush=True)
