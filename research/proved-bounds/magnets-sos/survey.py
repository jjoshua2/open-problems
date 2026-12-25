"""Value of the relaxation on one cell, to compare lattices and operator sets (solver values, not proofs).

    python3 survey.py NAME 'triangular((6,6))' 'pairs=99,triples=8,fours=6,chiral=6,local=99,odd=8' 1,0 [1e-2:200,1e-3:200]

The last argument lists penalties and iterations; the pyrochlore needs 3e-2:250,1e-2:150,3e-3:100,1e-3:100.
"""
import resource
import sys
import time
from fractions import Fraction
from lattices import *
from relax import Relaxation
from reduce import reduce
from solve import Solver, floor

name, cell, options, couplings = sys.argv[1:5]
plan = [x.split(":") for x in (sys.argv[5] if len(sys.argv) > 5 else "1e-3:400").split(",")]
start = time.time()
T = eval(f"operators({cell}, {options}, log=lambda *a, **k: None)")
P = reduce(Relaxation(T, [Fraction(x) for x in couplings.split(",")]), log=lambda *a, **k: None)
S = Solver(P)
w = None
for i, (rho, steps) in enumerate(plan):
    if i:
        S.change(float(rho))
        w = S.w
    S.rho = float(rho)
    S.run(int(steps), memory=20, every=int(steps), w=w)
V, lam = S.result()
dual = floor(P, V, lam)[1][0]
V, lam = S.polish(V, lam, 40)
print(f"SURVEY {name} | {cell} | {options} | {couplings} | blocks {[b.n for b in P.blocks]} | variables {len(P.keys)} | "
      f"primal {P.c @ S.y:.6f} dual {dual:.6f} polished {floor(P, V, lam)[1][0]:.6f} floor {S.repair(V, lam)[0]:.6f} | "
      f"{time.time()-start:.0f} s {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f} GB", flush=True)
