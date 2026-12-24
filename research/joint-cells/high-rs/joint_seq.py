"""Sequential single-process copy of joint.py (Pool uses threads instead of spawned processes). Same CLI."""
"""Fit shared numbers to several cells at once (law.py), or refit one cell by itself, by Newton steps with the kinetic curvature.

    python joint.py fit    start.npz out.npz rounds N@rs N@rs ...      start: a shared file, or a state fitted to one cell given as file:N@rs
    python joint.py refit  start.npz out.npz rounds N@rs               one cell, all its own parameters free
    python joint.py test   start.npz out.json 0 N@rs ...               energies of the states a shared file gives for these cells

env: DIM (2 or 3), CHAINS, DRAWS, BASIS (full; in 3D also wide and rpa, see law3.py), CORES, BURN, SEED

For log psi -> log psi + d.O a cell's energy is E + d.f + d.G.d with f = 2 cov(E_L, O), G = K <grad O grad O^T> (research/fixed-node-26/newton.py).
Cells are weighted by (rs / 30)^1.5, the size of the energies of the zero-point motion, so a relative loss counts the same at every density."""

import json
import multiprocessing as mp
import os
import sys
import threading
import time

import numpy as np

import os, sys
sys.path.insert(0, os.getcwd())
import guided

if os.environ.get("DIM", "2") == "3":
    import cellworker3 as cellworker
    import law3 as law
else:
    import cellworker
    import law

env = lambda k, d: type(d)(os.environ.get(k, d))
CHAINS, DRAWS, BASIS, CORES, BURN, SEED = env("CHAINS", 128), env("DRAWS", 24), env("BASIS", "full"), env("CORES", 4), env("BURN", 3000), env("SEED", 1)
ONE = "rpa1" if BASIS.startswith("rpa") else "one"  # how a state is carried from one cell
F0 = law.START["f0"]


class Pool:
    """one process per cell, CORES of them busy at a time, the slowest first"""

    def __init__(s, cells):
        # sequential, single-process variant: one thread per cell (same code, same RNG streams), run one at a time by the semaphore
        import threading as _t
        s.cells, s.pipes = cells, []
        for i, (N, rs) in enumerate(cells):
            a, b = mp.Pipe()
            _t.Thread(target=cellworker.serve, args=(b, N, rs, CHAINS, SEED * 1000 + i), daemon=True).start()
            s.pipes.append(a)

    def run(s, jobs):
        out, gate = [None] * len(jobs), threading.Semaphore(CORES)

        def one(i):
            with gate:
                s.pipes[i].send(jobs[i])
                out[i] = s.pipes[i].recv()

        ts = []
        for i in sorted(range(len(jobs)), key=lambda i: -s.cells[i][0]):
            ts.append(threading.Thread(target=one, args=(i,)))
            ts[-1].start()
            time.sleep(0.01)
        for t in ts:
            t.join()
        return out


def show(cell, r):
    return "%d@%g E %.1f +- %.1f sd %.0f flux %.0f +- %.0f arg %.2f/%.2f rhat %.2f" % (*cell, r["E"], r["se"], r["sd"], *r["flux"], *r["arg"], r["rhat"])


def thin(N, rs):
    return int(round(30 * (N / 26) ** 0.5)) if law.__name__ == "law" else int(round(8 * (N / 14) ** 0.4))


class Problem:
    """parameters Q = (shared numbers, one f0 per cell) for a joint fit, or a cell's own parameters"""

    def __init__(s, cells, shared):
        s.cells, s.shared = cells, shared
        if shared:
            M = [law.matrix(N, rs, BASIS) for N, rs in cells]
            s.m = M[0].shape[1]
            s.A, s.b = [], [law.known(N, rs, BASIS) for N, rs in cells]
            for i, a in enumerate(M):
                e = np.zeros((law.n, len(cells)))
                e[F0, i] = 1
                s.A.append(np.c_[a, e])
        else:
            s.A, s.b = [np.eye(law.n)], [np.zeros(law.n)]
        s.centred = law.__name__ == "law3"  # the field stays far inside its cap, so f0 is no more than a norm: keep the field centred instead of fitting f0
        if s.centred:
            for a in s.A:
                a[F0] = 0
        s.w = np.array([(rs / 30) ** 1.5 for _, rs in cells])
        s.w /= s.w.sum()


def widened(Q, basis):
    return law.widen(Q, basis) if law.__name__ == "law" else Q


def parse(c):
    N, rs = c.split("@")
    return int(N), float(rs)


def state(f, cell):
    """parameters of a cell and the target for its field's median, from a shared file or from `file:N@rs`, a state fitted to one cell"""
    if ":" in f:
        f, c = f.split(":")
        z = np.load(f)
        th = law.flat({k: z[k] for k in law.ORDER if k in z.files})
        if parse(c) == cell:
            return th, None, z["x"] if "x" in z.files else None
        return law.cell(law.lift(th, *parse(c), ONE), *cell, ONE), 0.0, None
    z = np.load(f)
    if "theta" in z.files:
        assert tuple(z["cell"]) == cell
        return z["theta"], None, z["x"]
    return law.cell(widened(z["Q"], str(z["basis"])), *cell, str(z["basis"])), float(z["centre"]), None


def main(mode, start, out, rounds, *cells):
    cells = [parse(c) for c in cells]
    subprocess_build(cells)
    pool = Pool(cells)
    if mode == "test":
        jobs = [dict(theta=t, burn=BURN, draws=DRAWS, thin=thin(*c), curve=0, centre=m) for c, (t, m, _) in ((c, state(start, c)) for c in cells)]
        res = pool.run(jobs)
        for c, r in zip(cells, res):
            print(show(c, r) + "  [%.0f s]" % r["t"][0], flush=True)
        json.dump({"%d@%g" % c: {k: np.asarray(r[k]).tolist() for k in ("E", "se", "sd", "flux", "arg", "rhat", "half", "n")} for c, r in zip(cells, res)}, open(out, "w"), indent=1)
        return
    pr = Problem(cells, mode == "fit")
    if mode == "fit":
        if ":" in start:
            f, c = start.split(":")
            z = np.load(f)
            Q = law.lift(law.flat({k: z[k] for k in law.ORDER if k in z.files}), *parse(c), BASIS)
        else:
            z = np.load(start)
            Q = widened(z["Q"], str(z["basis"]))
            if str(z["basis"]) != BASIS:  # the new functions start at zero
                old, Q = Q.reshape(-1, 4), np.zeros((len(Q) // 4, 6))
                Q[:, {("full", "wide"): [0, 1, 2, 4], ("rpa", "rpa6"): [0, 1, 2, 3]}[str(z["basis"]), BASIS]] = old
                Q = Q.ravel()
        q = np.r_[Q, np.zeros(len(cells))]

        def saver(out, q, x, hist, r):
            np.savez(out, Q=q[: pr.m], f0=q[pr.m :], basis=BASIS, centre=np.median([v["arg"][0] for v in r]), cells=np.array(cells), args=np.array([v["arg"] for v in r]),
                     E=np.array([h[4] for h in hist]), se=np.array([h[5] for h in hist]))

        x0, centre = None, 0.0
    else:
        q, centre, x = state(start, cells[0])
        q = q.copy()
        x0 = None if x is None else [x[np.random.default_rng(SEED).choice(len(x), CHAINS, replace=len(x) < CHAINS)]]

        def saver(out, q, x, hist, r):
            np.savez(out, theta=pr.A[0] @ q + pr.b[0], cell=np.array(cells[0]), x=x[0], E=np.array([h[4] for h in hist]), se=np.array([h[5] for h in hist]))

    if mode == "refit" and pr.centred:
        pr.b[0][F0] = q[F0]
    guided.fit(pr, pool, q, rounds, out, saver, x0, centre, show, thin, BURN, DRAWS, F0)


def subprocess_build(cells):
    """compile the engines before the workers need them"""
    import subprocess

    if law.__name__ == "law3":  # fn3.py compiles its own
        sys.path.insert(0, os.environ.get("DRESS3D", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../dress-3d")))
        import fn3

        for N in {N for N, _ in cells}:
            fn3.lib(N)
        return
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../fixed-node-26")
    src = max(os.path.getmtime(os.path.join(here, f)) for f in ("engine.cpp", "exchange.h", "clock.h", "cheap.h", "fast.h", "fields.h", "mover.h"))
    todo = [N for N in {N for N, _ in cells} if not os.path.exists(f"{here}/engine{N}.so") or os.path.getmtime(f"{here}/engine{N}.so") < src]
    for p in [subprocess.Popen(["bash", here + "/build.sh", str(N)]) for N in todo]:
        assert p.wait() == 0


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), *sys.argv[5:])
