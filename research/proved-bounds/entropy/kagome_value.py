"""The value of the triangular-magnet thread's 16-site kagome certificate, computed by the program that attacked this folder.

breaker/evaluate16.py works with configurations of 16 spins in place of coupling paths and shares no code with that certificate's run.py.
Its input here: T, the operators X and the matrix L that run.py itself uses (L comes out of its iteration, 4 minutes).
The two programs store operators in the same basis (coupling paths sorted by the reversed path, positive off-diagonal exchanges).

    python3 kagome_value.py /tmp/kagome/run.py          about 20 minutes, 3.8 GB; run kagome_cells.py first
"""
import os
import runpy
import sys
import numpy as np
from kagome_cells import HERE, load

other = load("other", sys.argv[1])
assert other.geometry_ok()
other.SECTORS = {S: other.sectors(S) for S in other.paths(other.N).dim}
T, R = other.TEMP, other.OVERLAPS
X = [{S: T * x for S, x in other.unpack(r, other.classes(r, c, other.BETA_X, 5 + j), True, other.STEP_X * other.numbers(d)).items()}
     for j, ((r, _), c, d) in enumerate(zip(R, other.CLASSES, other.DATA_X))]
A0, _ = other.exponent(X, T)
start = [other.unpack(r, other.classes(r, [other.parity(1, other.mirror), other.parity(-1, other.mirror)], other.BETA_L, 20 + j), False,
                      other.STEP_L * other.numbers(d)) for j, (r, d) in enumerate(zip(other.STARTS, other.DATA_L))]
A = {S: [a + sum(b) for a, *b in zip(A0[S], *(other.on_cluster(r, x, S) for r, x in zip(other.STARTS, start)))] for S in A0}
L = other.improve(A0, T, None, other.SINGLE, np.float32, A)
L = other.improve(A0, T, L, other.DOUBLE, np.float64)
del A, A0, start
sys.path.insert(0, os.path.join(HERE, "breaker"))
import evaluate
evaluate.read = lambda name: dict(name=name, lattice="kagome", P=list(other.SITES), c=[other.SITES[-1]], T=T, X=X, L={q: x.astype(float) for q, x in L.items()},
                                  overlaps=[(r, [h(p) for p in r]) for r, h in R], bonds=other.bonds())
sys.argv = ["evaluate16.py", "cert", "kagome16"]
runpy.run_path(os.path.join(HERE, "breaker/evaluate16.py"), run_name="__main__")
