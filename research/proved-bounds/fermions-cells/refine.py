"""Polishes a certificate of whole.py on a finer grid of momenta, so that Z(k) is positive for the momenta of the cells whose sides divide the grid.

    python3 refine.py name grid [steps] [margin]          certificates/name.npz -> certificates/name_gGRID.npz"""
import json
import os
import sys
import time
import relax
import solve
import cellproof
import proof
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def refine(name, grid, steps=40, margin=1e-7):
    t0 = time.time()
    say = lambda *a: print(*a, f"[{time.time() - t0:.0f}s]", flush=True)
    q, P, z, lam = cellproof.load(os.path.join(HERE, "certificates", name + ".npz"))
    P.regrid(z, grid)
    S = solve.Solver(P, 0.3)
    say(name, "grid", grid, f"{S.lift(z, lam)[0]:.6f}")
    for part in range(0, steps, 20):
        z, lam = S.polish(z, lam, 20, margin)
        say(f"  {part + 20} steps {S.lift(z, lam)[0]:.6f}")
    q["grid"] = grid
    np.savez_compressed(os.path.join(HERE, "certificates", f"{name}_g{grid}.npz"), q=json.dumps(q), z=np.concatenate(z), lam=lam, rows=P.rows,
                        scale=np.concatenate([b.scale for b in P.blocks]))
    C = proof.Certificate(q, P, z, lam)
    cells = [(a, a, False) for a in (8, 12, 16, 20, 24, 32, 48) if grid % a == 0 and a >= q['odd'][0]] + [(18, 18, False)]
    say("PROVED", "  ".join(f"{c[0]}x{c[1]}: {C.floor(c, q['density'])[0]:.6f}" for c in cells))


if __name__ == "__main__":
    a = sys.argv
    refine(a[1], int(a[2]), *([int(a[3])] if a[3:] else []), *([float(a[4])] if a[4:] else []))
