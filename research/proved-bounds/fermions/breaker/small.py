"""Finishes check_small.py: searches the box-3 certificate at U = 4, t' = -0.3 with the author's search (on the referee's copy), then compares floors with exact
energies computed by the referee's own diagonalisation (ed_test.py), for the three cells that were cut off and some more."""
import sys, os, time
sys.path.insert(0, "/tmp/brk_c")
import certify, proof
import numpy as np
t = time.time()
name, U, tp = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
q = dict(certify.DEFAULT, U=U, tp=tp, density=0.7, odd=[3]*5, even=[3]*5, cubic=1, quartic=1, pairs=2)
certify.search(q, name, log=certify.silent)
C = proof.Certificate(*certify.load(name))
print(name, "U", U, "t'", tp, "value", C.value, "mu", C.lam[0], "time", round(time.time() - t), "s", flush=True)
from ed_test import Cell, lowest
for (Lx, Ly, anti), nu, nd in [((3,3,False),3,3), ((3,3,False),4,4), ((3,3,False),5,2), ((3,3,True),3,3), ((3,3,True),4,3), ((4,4,False),3,3), ((4,4,True),3,3), ((3,4,True),4,4), ((3,5,True),3,3)]:
    f = C.floor((Lx, Ly, anti), (nu + nd) / (Lx * Ly))
    cell = Cell(Lx, Ly, anti)
    codes, e, v = lowest(cell, nu, nd, tp, U, k=6)
    print(f"{Lx}x{Ly} {'PA' if anti else 'P'} {nu}+{nd}: floor {f[0]:.6f} (lift {f[1]:.1e}) exact {e / cell.V:.6f} difference {e / cell.V - f[0]:.4f} {'ok' if f[0] <= e / cell.V else 'VIOLATED'}  {time.time()-t:.0f}s", flush=True)
