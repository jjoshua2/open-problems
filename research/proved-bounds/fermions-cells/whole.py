"""Searches a certificate that holds on every cell with sides of at least the largest box.

    python3 whole.py name '{"U": 8, "density": 0.875, "odd": [5, 5, 5, 5, 5], "grid": 9}' '[[rho, steps, rescale], ...]' '[[grid, [[rho, steps], ...]], ...]' [start]

First on the coarse grid of q, then on finer grids of momenta, then polishing on the last one. start: an earlier search with the same operators and grid."""
import json
import os
import sys
import time
import relax
import certify
import balance
import proof
import solve
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = dict(U=8.0, tp=0.0, density=0.875, grid=9, odd=[5] * 5, even=[5] * 5, cubic=3, quartic=2, pairs=8, bond=1, still=3, wide=certify.WIDE, only=["h", "h+"])
COARSE = [[1.0, 80], [1.0, 120, 1], [1.0, 300, 1], [0.3, 100]]
FINE = [[14, [[0.3, 100]]], [20, [[0.3, 60]]]]
MEMORY = int(os.environ.get("MEMORY", 16))
MARGIN = float(os.environ.get("MARGIN", 1e-5))


def scales(P):
    return np.concatenate([b.scale for b in P.blocks])


def keep(name, q, P, z, lam, log):
    np.savez_compressed(os.path.join(HERE, "certificates", name + ".npz"), q=json.dumps(q), z=np.concatenate(z), lam=lam, rows=P.rows, scale=scales(P))
    C = proof.Certificate(q, P, z, lam)
    log("PROVED", name, "  ".join(f"{c[0]}x{c[1]}: {C.floor(c, q['density'])[0]:.6f}" for c in [(8, 8, False), (12, 12, True), (6, 48, False), (32, 32, False)]
                                  if min(c[:2]) >= max(max(b.boxes) for b in P.blocks)), f"value {C.value:.6f}")


def search(name, q, coarse, fine, start=None):
    t0 = time.time()
    say = lambda *a, **k: print(*a, f"[{time.time() - t0:.0f}s]", flush=True)
    P = relax.build(q, log=say)
    B, w = P.blocks, None
    state = os.path.join(HERE, "build", name + ".npz")
    if start:
        d = np.load(os.path.join(HERE, "build", start + ".npz"))
        P.rescale(scales=np.split(d["scale"], np.cumsum([b.n for b in B])[:-1]))
        S = solve.Solver(P, coarse[0][0])
        w = S.start_from(d["state"].astype(float))
    else:
        S = solve.Solver(P, 3e-2)
        S.run(80, every=80, log=say, memory=MEMORY)
        S.change(1e-2)
        S.run(40, every=40, w=S.w, log=say, memory=MEMORY)
        v = [x / b.size for b, x in zip(B, P.collect(S.view(S.s)))]
        S.rho = coarse[0][0]
        w = S.start_at(P.matrices(v), [np.zeros(len(b.count)) for b in B])
    say(f"solver: {S.lu.nnz / 1e6:.0f}M factor entries, {S.m} moments, {S.e} equalities, {len(S.weight)} matrix entries")
    for i, (rho, n, *again) in enumerate(coarse):
        if again and again[0]:
            f = balance.factors(P, S, rho)
            old = S.state()
            P.rescale(scales=[b.scale * x for b, x in zip(B, f)])
            del S
            S = solve.Solver(P, rho)
            w = S.start_from(old, f)
        elif i:
            S.change(rho); w = S.w
        z, lam = S.run(n, every=100, w=w, log=say, memory=MEMORY)
        np.savez(state, scale=scales(P), state=S.state().astype(np.float32))
        a, b = S.polish(z, lam, 40, 1e-9)
        say(f"POLISHED {S.lift(a, b)[0]:.6f} energy {P.c @ S.y:.6f} rho {rho} (coarse grid)")
    grid = q["grid"]
    for new, steps in fine:
        at = certify.finer(P, S, z, grid, new)
        S = solve.Solver(P, steps[0][0] if steps else 0.3, S)
        w = S.start_at(*at)
        for i, (rho, n) in enumerate(steps):
            if i:
                S.change(rho); w = S.w
            z, lam = S.run(n, every=50, w=w, log=say, memory=int(os.environ.get("FINE_MEMORY", MEMORY)))
        if not steps:
            z = at[1]
        grid = new
        np.savez(state.replace(".npz", f"_{new}.npz"), scale=scales(P), state=S.state().astype(np.float32)) if steps else None
        z1, lam1 = S.polish(z, lam, 40, MARGIN)
        say(f"POLISHED {S.lift(z1, lam1)[0]:.6f} energy {P.c @ S.y:.6f} grid {new}")
        keep(name, dict(q, grid=new), P, z1, lam1, say)


if __name__ == "__main__":
    q = dict(BASE, **json.loads(sys.argv[2]))
    if q["wide"] == "narrow":
        q["wide"] = certify.NARROW
    args = [json.loads(x) for x in sys.argv[3:5]]
    search(sys.argv[1], q, args[0] if args else COARSE, args[1] if args[1:] else FINE, *sys.argv[5:6])
