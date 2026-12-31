"""Searches certificates that hold on every cell with sides of at least 5 sites, and saves them.

    python3 certify.py name '{"U": 8, "density": 0.875}'          search from scratch (about 5 minutes)
    python3 certify.py name '{"U": 12}' start                     start from the last matrices of `start` (2 minutes)

The dictionary changes entries of DEFAULT; see relax.build. The search has three stages:
1. operators scaled to norm 1, large penalties: the moments converge;
2. plain operators, small penalties: the matrices Z converge;
3. polishing on a grid of FINE by FINE momenta, which makes Z(k) positive for all momenta of all cells.
Certificates go to certificates/name.npz, and the matrices of the solver to build/name.npy.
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
DEFAULT = dict(U=8.0, tp=0.0, density=0.875, grid=10, odd=[5, 5, 4, 4, 3], even=[5, 5, 4, 4, 3], cubic=3, quartic=2, pairs=8, bond=1)
FIRST = ((0.1, 100), (3e-2, 100))
SECOND = ((3e-2, 100), (1e-2, 100), (3e-3, 80), (1e-3, 80))
AGAIN = ((3e-2, 60), (1e-2, 60), (3e-3, 60), (1e-3, 70))
FINE, STEPS, MARGIN = 20, 25, 1e-5
silent = lambda *a, **k: None


def path(name):
    return os.path.join(HERE, "certificates", name + ".npz")


def state(name):
    return os.path.join(HERE, "build", name + ".npy")


def save(name, q, P, z, lam):
    np.savez_compressed(path(name), q=json.dumps(q), z=np.concatenate(z), lam=lam, scale=np.concatenate([b.scale for b in P.blocks]),
                        middle=next(b.middle for b in P.blocks if b.one))


def load(name):
    """A stored certificate: parameters, the relaxation in the basis of operators that was used, weights and multipliers."""
    d = np.load(path(name), allow_pickle=False)
    q = json.loads(str(d["q"]))
    P = relax.build(q, log=silent)
    P.rescale(scales=np.split(d["scale"], np.cumsum([b.n for b in P.blocks])[:-1])).center(middle=d["middle"])
    return q, P, np.split(d["z"], np.cumsum([len(b.count) for b in P.blocks])[:-1]), d["lam"]


def iterate(P, w, steps, log):
    S = solve.Solver(P, steps[0][0])
    w = S.start_from(*w) if w else None
    for i, (rho, n) in enumerate(steps):
        if i:
            S.change(rho)
            w = S.w
        S.rho = rho
        z, lam = S.run(n, every=n, w=w, log=log)
    return S, z, lam


def search(q, name, start=None, log=print):
    t = time.time()
    P = relax.build(q, log=silent)
    ones = [np.ones(b.n) for b in P.blocks]
    if start:
        P.center(middle=np.load(path(start))["middle"])
        w, second = (np.load(state(start)),), AGAIN
    else:
        S, _, _ = iterate(P, None, ((0.1, 60),), silent)
        P.rescale(S.y).center(S.y)
        S, _, _ = iterate(P, None, FIRST, log)
        w, second = (S.state(), [1 / b.scale for b in P.blocks]), SECOND
        P.rescale(scales=ones)
    S, z, lam = iterate(P, w, second, log)
    np.save(state(name), S.state())
    if q.get("side", 0):
        z, lam = S.polish(z, lam, STEPS)
    else:
        q = dict(q, grid=FINE)
        z = P.regrid(z, FINE)
        z, lam = solve.Solver(P, S.rho).polish(z, lam, STEPS, MARGIN)
    save(name, q, P, z, lam)
    C = proof.Certificate(q, P, z, lam)
    if log is silent:
        return
    cells = [(q["side"], q["side"], False)] if q.get("side", 0) else [(8, 8, False), (12, 12, True), (6, 48, False), (32, 32, False)]
    log(name, q, f"value {C.value:.6f} mu {lam[0]:.4f} floors", *(f"{c[0]}x{c[1]}: {C.floor(c, q['density'])[0]:.6f}" for c in cells),
        f"time {time.time()-t:.0f}s", flush=True)


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    search(dict(DEFAULT, **json.loads(sys.argv[2])), sys.argv[1], *sys.argv[3:4])
