"""Improves a stored certificate (or a raw search result) by alternating projections, then proves it.   python3 polish.py 8x8pp 3.05 STEPS [raw.npz]"""
import sys
import relax          # first: it sets the number of threads
import numpy as np
import certify
import solve
from reduce import project

if __name__ == "__main__":
    cell, h, steps = sys.argv[1], sys.argv[2], int(sys.argv[3])
    if len(sys.argv) > 4:
        P = certify.problem(cell, h)
        raw = np.load(sys.argv[4], allow_pickle=False)
        Z = [[raw[f"z{b}_{k}"] for k in range(len(B.real))] for b, B in enumerate(P.blocks)]
        lam = project(P, raw["lam"])
    else:
        P, Z, lam = certify.unpack(cell, h)
    S = solve.Solver(P)
    while steps > 0:
        Z, lam = S.polish(Z, lam, min(steps, 50))
        low, *cert = S.repair(Z, lam)
        steps -= 50
        print("left", steps, "floor", low, flush=True)
    certify.pack(cell, h, P, *cert)
    del P, S
    certify.store(cell, h, certify.replay(cell, h))
