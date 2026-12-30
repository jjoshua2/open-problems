"""Searches certificates that hold on every cell with sides of at least 5 sites, and saves them.

    python3 certify.py name '{"U": 8, "density": 0.875}'          search from scratch
    python3 certify.py name '{"U": 12}' start                     start from the matrices of the search `start` with the same operators
    python3 certify.py name '{"U": 8}' resume                     go on from the last matrices that a search has left

The dictionary changes entries of DEFAULT; see relax.build. The search has three stages:
1. a grid of 9 by 9 momenta with falling penalties; the matrices of the solver go to build/name.npy;
2. the matrices are interpolated to a grid of MIDWAY by MIDWAY momenta and the solver goes on there, then the same with FINE by FINE momenta;
3. polishing on this last grid, which makes Z(k) positive for all momenta of all cells.
Certificates go to certificates/name.npz.
"""
import json
import os
import sys
import time
import relax          # first: it limits the linear algebra to one core
import numpy as np
import proof
import solve

HERE = os.path.dirname(os.path.abspath(__file__))
TRIANGLES = [(1, 1, 2), (1, 2, 1), (1, 1, 4), (1, 4, 1), (2, 2, 4), (2, 4, 2), (1, 5, 2), (2, 5, 1)]
WIDE = dict(screen=8, triple=6, five=5, full=2, triangle=TRIANGLES)                 # 384 operators that remove an electron
NARROW = dict(screen=5, triple=6, five=2, full=2, triangle=TRIANGLES[:4])           # 212 of them, three to four times faster
DEFAULT = dict(U=8.0, tp=0.0, density=0.875, grid=9, odd=[5, 5, 5, 5, 4], even=[5, 5, 4, 4, 3], cubic=3, quartic=2, pairs=8, bond=1, wide=WIDE, still=3)
SCRATCH = ((3e-2, 80), (1e-2, 100), (3e-3, 80), (1e-3, 80), (3e-4, 40))
AGAIN = ((1e-2, 60), (3e-3, 60), (1e-3, 60), (3e-4, 40))
FINER = ((3e-3, 40), (1e-3, 50), (3e-4, 50))
LAST = ()                                               # the short search goes from the middle grid to the polishing
LONG = ((3e-4, 50), (1e-4, 40))                         # `resume` goes on with this on the last grid
MIDWAY, FINE = 14, 20
MARGIN = float(os.environ.get("MARGIN", 1e-5))          # least eigenvalue on the last grid; more of it helps between the momenta of the grid
STEPS = int(os.environ.get("STEPS", 25))                # of the last polishing
MEMORY = int(os.environ.get("MEMORY", 10))              # steps that the acceleration remembers on the finer grids; the wide set needs 0.23 GB for each
MIDDLE = np.load(os.path.join(HERE, "middle.npy"))      # numbers subtracted from the operators of the block n0: about their means at U = 8, n = 0.875
silent = lambda *a, **k: None


def path(name):
    return os.path.join(HERE, "certificates", name + ".npz")


def state(name):
    return os.path.join(HERE, "build", name + ".npy")


def save(name, q, P, z, lam):
    part = path("raw_" + name)                          # so that a replay never sees half a file
    np.savez_compressed(part, q=json.dumps(q), z=np.concatenate(z), lam=lam, rows=P.rows, scale=np.concatenate([b.scale for b in P.blocks]),
                        middle=next(b.middle for b in P.blocks if b.one))
    os.replace(part, path(name))


def load(name):
    """A stored certificate, by name or path: parameters, the relaxation in the basis of operators that was used, weights and multipliers."""
    d = np.load(name if name.endswith(".npz") else path(name), allow_pickle=False)
    q = json.loads(str(d["q"]))
    P = relax.build(q, log=silent, rows=d["rows"] if "rows" in d.files else None)
    P.rescale(scales=np.split(d["scale"], np.cumsum([b.n for b in P.blocks])[:-1])).center(middle=d["middle"])
    return q, P, np.split(d["z"], np.cumsum([len(b.count) for b in P.blocks])[:-1]), d["lam"]


def centered(P):
    return P.center(middle=MIDDLE) if next((b.n for b in P.blocks if b.one), 0) == len(MIDDLE) else P


def iterate(P, steps, log, w=None, at=None, name=None, memory=20, same=None):
    """Runs the stages (rho, iterations) from solver matrices w, or from moments and weights at = (y, z), or from nothing."""
    S = solve.Solver(P, steps[0][0], same)
    log(f"solver ready: {S.m} moments, {S.e} equalities, {len(S.size)} matrices", flush=True)
    w = S.start_from(w) if w is not None else S.start_at(*at) if at else None
    for i, (rho, n) in enumerate(steps):
        if i:
            S.change(rho)
            w = S.w
        z, lam = S.run(n, every=min(n, 40), w=w, log=log, memory=memory)
        if name:
            np.save(state(name), S.state())
    return S, z, lam


def finer(P, S, z, old, new):
    """Gram matrices and weights of the solver S on another grid of momenta."""
    gram, X, counts = [], iter(S.view(S.s)), [len(b.shapes()) for b in P.blocks]
    z = P.regrid(z, new)
    for b, n in zip(P.blocks, counts):
        gram += b.interpolate([next(X) for _ in range(n)], old, new)
    return gram, z


def search(q, name, start=None, log=print):
    """start: the name of an earlier search with the same operators on the same coarse grid."""
    t = time.time()
    P = centered(relax.build(q, log=log))
    if start:
        S, z, lam = iterate(P, AGAIN, log, w=np.load(state(start)), name=name)
    else:
        S, z, lam = iterate(P, SCRATCH, log, name=name)
    middle(q, name, P, S, z, log, t, LAST)


def resume(name, q, log=print, steps=None):
    """Goes on from the last matrices that a search has left, on whatever grid they are. steps: other stages for the last grid."""
    t = time.time()
    P = centered(relax.build(q, log=log))
    S = solve.Solver(P, 3e-4)
    have = [(g, s) for g, s in ((FINE, "last_"), (MIDWAY, "fine_"), (q["grid"], "")) if os.path.exists(state(s + name))]
    grid, tag = have[0]
    if grid != q["grid"]:
        P.regrid([np.zeros(len(b.count)) for b in P.blocks], grid)
        S = solve.Solver(P, 3e-4, S)
    S.step(S.start_from(np.load(state(tag + name))), 1.5)
    z, lam = S.repair(*S.result())
    if grid == q["grid"]:
        middle(q, name, P, S, z, log, t, steps or LAST)
    else:
        last(q, name, P, S, z, lam, grid, log, t, LONG if steps is None else steps)


def middle(q, name, P, S, z, log, t, steps=()):
    S, z, lam = iterate(P, FINER, log, at=finer(P, S, z, q["grid"], MIDWAY), name="fine_" + name, memory=MEMORY, same=S)
    last(q, name, P, S, z, lam, MIDWAY, log, t, steps)


def last(q, name, P, S, z, lam, grid, log, t, steps):
    """The finest grid and the polishing."""
    if steps:
        at = finer(P, S, z, grid, FINE) if grid != FINE else (S.view(S.s), z)
        S, z, lam = iterate(P, steps, log, at=at, name="last_" + name, memory=MEMORY, same=S)
    elif grid != FINE:
        z = P.regrid(z, FINE)
        S = solve.Solver(P, 3e-4, S)
    q = dict(q, grid=FINE)
    z, lam = S.polish(z, lam, STEPS, MARGIN)
    C = proof.Certificate(q, P, z, lam)
    cells = [(8, 8, False), (12, 12, True), (6, 48, False), (32, 32, False)]
    floors, old = [C.floor(c, q["density"])[0] for c in cells], -np.inf
    if os.path.exists(path(name)):
        C0 = proof.Certificate(*load(name))
        old = min(C0.floor(c, q["density"])[0] for c in cells)
    if min(floors) > old:
        save(name, q, P, z, lam)
    log(name, q, f"value {C.value:.6f} (before {old:.6f}) mu {lam[0]:.4f} floors", *(f"{c[0]}x{c[1]}: {f:.6f}" for c, f in zip(cells, floors)),
        f"time {time.time()-t:.0f}s", flush=True)


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    q = dict(DEFAULT, **json.loads(sys.argv[2]))
    if q["wide"] == "narrow":
        q["wide"] = NARROW
    if sys.argv[3:4] == ["resume"]:
        resume(sys.argv[1], q, steps=json.loads(sys.argv[4]) if sys.argv[4:] else None)
    else:
        search(q, sys.argv[1], *sys.argv[3:4])
