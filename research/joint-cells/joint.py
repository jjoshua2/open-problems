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
MU, EFF = 0.37, 0.8
F0 = law.START["f0"]


class Pool:
    """one process per cell, CORES of them busy at a time, the slowest first"""

    def __init__(s, cells):
        ctx = mp.get_context("spawn")
        s.cells, s.pipes = cells, []
        for i, (N, rs) in enumerate(cells):
            a, b = ctx.Pipe()
            ctx.Process(target=cellworker.serve, args=(b, N, rs, CHAINS, SEED * 1000 + i), daemon=True).start()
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


class SeqPool:
    """one cell process at a time, started for its job and stopped after it, so memory stays at one cell.
    The walkers of each cell are kept here between rounds and handed back, because the worker itself forgets them."""

    def __init__(s, cells):
        s.cells, s.x, s.peak = cells, [None] * len(cells), 0

    def run(s, jobs):
        import resource

        ctx = mp.get_context("spawn")
        out = []
        for i, ((N, rs), j) in enumerate(zip(s.cells, jobs)):
            j = dict(j)
            if "x" not in j and s.x[i] is not None:
                j["x"] = s.x[i]
            a, b = ctx.Pipe()
            p = ctx.Process(target=cellworker.serve, args=(b, N, rs, CHAINS, SEED * 1000 + i), daemon=True)
            p.start()
            b.close()
            a.send(j)
            r = a.recv()
            a.send(None)
            p.join(60)
            if p.is_alive():
                p.terminate()
            s.x[i] = r["x"]
            out.append(r)
        s.peak = max(s.peak, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        print("   peak worker RSS %.0f MB" % (s.peak / 1024), flush=True)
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


def newton(pr, pool, q, rounds, out, saver, x0=None, centre=0.0):
    if law.__name__ == "law":  # 2D: guided samples and the direct curvature for the zeros
        return guided.fit(pr, pool, q, rounds, out, saver, x0, centre, show, thin, BURN, DRAWS, F0)
    m = len(q)
    G = S = 0
    nz = 0
    hist, x, t0 = [], x0, time.time()
    for it in range(rounds):
        jobs = []
        for i, ((N, rs), A, b) in enumerate(zip(pr.cells, pr.A, pr.b)):
            first = it == 0
            j = dict(theta=A @ q + b, burn=(BURN if x0 is None else 600) if first else (20 if law.__name__ == "law" else 8) * thin(N, rs), draws=DRAWS, thin=thin(N, rs), curve=1 if it < 3 else 4)
            if first and x0 is None:
                j["centre"] = centre
            if first and x0 is not None:
                j["x"] = x0[i]
            jobs.append(j)
        rs_ = pool.run(jobs)
        if it == 0 and x0 is None:  # f0 was set by the workers
            for i, r in enumerate(rs_):
                if pr.centred:
                    pr.b[i][F0] = r["theta"][F0]
                else:
                    q[pr.m + i if pr.shared else F0] = r["theta"][F0]
        f = sum(w * A.T @ r["f"] for w, A, r in zip(pr.w, pr.A, rs_))
        g = sum(w * A.T @ r["G"] @ A for w, A, r in zip(pr.w, pr.A, rs_))
        damp = sum(w * MU * 5e5 / N / rs**2 * A.T @ r["S"] @ A for w, A, r, (N, rs) in zip(pr.w, pr.A, rs_, pr.cells))
        W = sum(w * w * r["sdc"] ** 2 * A.T @ r["S"] @ A / (EFF * r["n"]) for w, A, r in zip(pr.w, pr.A, rs_))  # covariance of f / 2
        k_ = rs_[0]["m"]
        G = (nz * G + k_ * g) / (nz + k_) if nz else g
        nz += k_
        S = (it * S + damp) / (it + 1)
        hist.append((q.copy(), f, W, sum(w * r["E"] for w, r in zip(pr.w, rs_)), [r["E"] for r in rs_], [r["se"] for r in rs_]))
        d = np.sqrt(np.diag(G))
        d = np.where(d > 0, d, 1.0)  # numbers that are held have no gradient and stay where they are
        M = (G + S) / d[:, None] / d + 2 * law.n / nz * np.eye(m)
        l, V = np.linalg.eigh(M)
        U = V / np.sqrt(np.maximum(l, 1e-9)) / d[:, None]
        k = max(0, min(it, int(0.4 * (it + 1))))
        late = hist[k:]
        back = M * d[:, None] * d
        a = np.mean([U.T @ (back @ (h[0] - q)) - 0.5 * U.T @ h[1] for h in late], 0)
        noise = np.einsum("ik,ij,jk->k", U, np.mean([h[2] for h in late], 0) / len(late), U)
        keep = np.clip(1 - 1.5 * noise / np.maximum(a * a, 1e-30), 0, 1)
        dq = U @ (keep * a)
        lim = 1.0
        for (N, rs), A, r in zip(pr.cells, pr.A, rs_):  # no cell may change too much in a round
            v = A @ dq
            lim = min(lim, env("STEP", 0.35) / max(np.sqrt(v @ r["S"] @ v), 1e-9), np.sqrt(5e5 / N / rs**2 / max(v @ r["G"] @ v, 1e-9)))
        gain = -((keep * (2 - keep)) * a * a).sum()
        print("round %d  weighted E %.1f  modes %d/%d  model gain %.1f  step %.2f  [%.0f s]" % (it, hist[-1][3], (keep > 0).sum(), m, gain, lim, time.time() - t0))
        for c, r in zip(pr.cells, rs_):
            print("   " + show(c, r) + "  [%.0f + %.0f s]" % r["t"])
        sys.stdout.flush()
        q = q + lim * dq
        x = [r["x"] for r in rs_]
        if pr.centred:
            for b, r in zip(pr.b, rs_):
                b[F0] -= r["arg"][0]
        saver(out, q, x, hist, rs_)
    return q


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
    pool = SeqPool(cells) if os.environ.get("SEQ") == "1" else Pool(cells)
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
        if os.environ.get("RESUME") and os.path.exists(out):
            c = np.load(out, allow_pickle=True)
            assert np.array_equal(np.asarray(c["cells"], float), np.asarray(cells, float)), "checkpoint cells differ"
            q = np.r_[c["Q"], c["f0"]]
            rounds_done = int(c["rounds_done"]) if "rounds_done" in c.files else 0
            rounds = max(0, rounds - rounds_done)
            if "x0" in c.files and hasattr(pool, "x"):
                pool.x = [c["x%d" % i] for i in range(len(cells))]
            print("resume from %s after %d rounds, %d to go" % (out, rounds_done, rounds), flush=True)
        else:
            rounds_done = 0

        def saver(out, q, x, hist, r):
            nonlocal rounds_done
            rounds_done += 1
            tmp = out + ".tmp.npz"
            np.savez(tmp, Q=q[: pr.m], f0=q[pr.m :], basis=BASIS, rounds_done=rounds_done, **{"x%d" % i: np.asarray(v) for i, v in enumerate(x)}, centre=np.median([v["arg"][0] for v in r]), cells=np.array(cells), args=np.array([v["arg"] for v in r]),
                     E=np.array([h[4] for h in hist]), se=np.array([h[5] for h in hist]))
            os.replace(tmp, out)

        x0, centre = None, 0.0
        if rounds_done and hasattr(pool, "x") and all(v is not None for v in pool.x):
            x0 = pool.x  # walkers carried over: no new burn-in from scratch and f0 kept
    else:
        q, centre, x = state(start, cells[0])
        q = q.copy()
        x0 = None if x is None else [x[np.random.default_rng(SEED).choice(len(x), CHAINS, replace=len(x) < CHAINS)]]

        def saver(out, q, x, hist, r):
            np.savez(out, theta=pr.A[0] @ q + pr.b[0], cell=np.array(cells[0]), x=x[0], E=np.array([h[4] for h in hist]), se=np.array([h[5] for h in hist]))

    if mode == "refit" and pr.centred:
        pr.b[0][F0] = q[F0]
    newton(pr, pool, q, rounds, out, saver, x0, centre)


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
