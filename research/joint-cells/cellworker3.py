"""cellworker.py for the 3D gas.  Uses engine3.cpp, fn3.py and jstate3.py of research/dress-3d."""

import os
import sys
import time


def serve(pipe, N, rs, chains, seed):
    os.environ.update(OMP_NUM_THREADS="1", XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1")
    sys.path.insert(0, os.environ.get("DRESS3D", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../dress-3d")))
    import numpy as np, fn3, law3 as law

    assert tuple(law.ORDER) == tuple(fn3.KEYS)
    g = fn3.Gas(N, rs)
    tau = 0.03 * (14 / N) ** 0.6 * (9 / rs) ** 0.5
    x = g.start(chains, seed)
    rng = np.random.default_rng(seed)
    sd_ = lambda: int(rng.integers(1 << 30))
    mse = lambda e: (float(e.mean()), float(e.mean(1).std(ddof=1) / np.sqrt(len(e))))

    def argument(t, x, eps=1e-3):
        def f(e):
            t2 = t.copy()
            for k in ("fg", "fv", "ft", "fs", "f0"):
                t2[law.START[k] : law.START[k] + law.SIZE[k]] *= e
            return g.ev(law.unflat(t2), x)["val"]

        return (f(eps) - f(0)) / eps

    while True:
        try:
            job = pipe.recv()
        except EOFError:
            return
        if job is None:
            return
        t0 = time.time()
        theta, burn, draws, thin = job["theta"].copy(), job["burn"], job["draws"], job["thin"]
        x = job.get("x", x)
        if job.get("centre") is not None:
            for k in range(3):
                x, acc = g.sample(law.unflat(theta), x, sd_(), 0, 1, burn // 3, tau)
                x = x[:, -1]
                theta[law.START["f0"]] += job["centre"] - np.median(argument(theta, x))
        P = law.unflat(theta)
        xs, acc = g.sample(P, x, sd_(), burn // thin, draws, thin, tau)
        tau *= np.clip(acc[0] / 0.6, 0.7, 1.4)
        x = xs[:, -1]
        o = g.ev(P, xs)
        e = o["E"]
        a = argument(theta, x)
        h = draws // 2
        b = np.concatenate([e[:, :h], e[:, h : 2 * h]])
        r = dict(theta=theta, x=x, E=e.mean(), se=mse(e)[1], sd=e.std(), acc=acc[0], flux=mse(g.K * (-o["lap"] - 2 * o["g2"])), arg=(np.median(a), a.std()), n=e.size, kin=g.K * o["g2"].mean(),
                 rhat=float(np.sqrt((h - 1) / h + b.mean(1).var(ddof=1) / b.var(1, ddof=1).mean())), half=(e[:, :h].mean(), e[:, h:].mean()), max=e.max(), tau=tau)
        t1 = time.time()
        if job["curve"]:
            Y = xs.reshape(-1, N, 3)
            f_ = e.reshape(-1)
            j = np.arange(rng.integers(job["curve"]), len(Y), job["curve"])
            z = rng.normal(size=(len(j), N, 3))
            O = g.derivs(P, Y)
            R = (g.derivs(P, Y[j] + 1e-4 * z) - g.derivs(P, Y[j] - 1e-4 * z)) / 2e-4
            for k in law.FIXED + tuple(os.environ.get("HOLD", "").split()):
                O[:, law.START[k] : law.START[k] + law.SIZE[k]] = R[:, law.START[k] : law.START[k] + law.SIZE[k]] = 0
            md = np.median(f_)
            cut = 8 * np.median(np.abs(f_ - md))
            ec = np.clip(f_, md - cut, md + cut)
            O = np.clip(O, *np.quantile(O, [0.0005, 0.9995], axis=0))
            O = O - O.mean(0)
            cl = 8 * np.sqrt((R**2).mean(0))
            R = np.clip(R, -cl, cl)
            r.update(f=2 * O.T @ (ec - ec.mean()) / len(f_), S=O.T @ O / len(f_), G=g.K * R.T @ R / len(R), m=len(R), sdc=ec.std())
        r["t"] = (t1 - t0, time.time() - t1)
        pipe.send(r)
