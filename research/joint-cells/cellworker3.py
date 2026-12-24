"""cellworker.py for the 3D gas.  Uses engine3.cpp, fn3.py and jstate3.py of research/dress-3d (245b149 or later).

Training samples come from psi^2 (1 + guide |grad ln psi|^2) and carry weights, tests sample psi^2 itself.  env HOLD: parameters that stay where they are"""

import os
import sys
import time


def serve(pipe, N, rs, chains, seed):
    os.environ.update(OMP_NUM_THREADS="1", XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1")
    sys.path.insert(0, os.environ.get("DRESS3D", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../dress-3d")))
    import numpy as np, fn3, law3 as law
    from guided import curvature

    assert tuple(law.ORDER) == tuple(fn3.KEYS)
    g = fn3.Gas(N, rs)
    tau = 0.03 * (14 / N) ** 0.6 * (9 / rs) ** 0.5
    x = g.start(chains, seed)
    rng = np.random.default_rng(seed)
    sd_ = lambda: int(rng.integers(1 << 30))
    guide = None
    moves = np.concatenate([np.full(law.SIZE[k], k in ("h", "orb", "flow")) for k in law.ORDER])  # parameters that move the zeros
    held = np.concatenate([np.full(law.SIZE[k], k in law.FIXED + tuple(os.environ.get("HOLD", "").split())) for k in law.ORDER])

    def mse(e, W):
        """weighted mean and its error from the scatter of the chains"""
        m = (W * e).sum() / W.sum()
        c = (W * (e - m)).mean(1) / W.mean()
        return float(m), float(np.sqrt((c**2).sum() / (len(c) - 1) / len(c)))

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
        if job["curve"] and guide is None:
            x = g.sample(P, x, sd_(), 0, 1, burn, tau)[0][:, -1]
            guide = 1 / (2 * np.median(g.ev(P, x)["g2"]))
        k = guide if job["curve"] else 0.0
        xs, acc = g.sample(P, x, sd_(), burn // thin, draws, thin, tau, guide=k)
        tau *= np.clip(acc[0] / 0.6, 0.7, 1.4)
        x = xs[:, -1]
        o = g.ev(P, xs)
        W = 1 / (1 + k * o["g2"])
        W /= W.mean()
        e = o["E"]
        a = argument(theta, x)
        h = draws // 2
        b = np.concatenate([e[:, :h], e[:, h : 2 * h]])
        mean, se = mse(e, W)
        r = dict(theta=theta, x=x, E=mean, se=se, sd=np.sqrt((W * (e - mean) ** 2).mean()), acc=acc[0], flux=mse(g.K * (-o["lap"] - 2 * o["g2"]), W), arg=(np.median(a), a.std()), n=e.size,
                 kin=g.K * (W * o["g2"]).mean(), rhat=float(np.sqrt((h - 1) / h + b.mean(1).var(ddof=1) / b.var(1, ddof=1).mean())), half=(mse(e[:, :h], W[:, :h])[0], mse(e[:, h:], W[:, h:])[0]), max=e.max(), tau=tau)
        t1 = time.time()
        if job["curve"]:
            Y, w, f_ = xs.reshape(-1, N, 3), W.reshape(-1), e.reshape(-1) - mean
            O = g.derivs(P, Y)
            O[:, held] = 0
            centre = w @ O / len(w)
            O -= centre
            F = 2 * (w * f_)[:, None] * O
            j = np.arange(rng.integers(job["curve"]), len(Y), job["curve"])
            z = rng.normal(size=(len(j), N, 3))
            eps = 1e-4
            around = [Y[j] + eps * z, Y[j] - eps * z]
            q = [g.ev(P, y) for y in around]
            O1, O2 = (g.derivs(P, y) for y in around)
            O1[:, held] = O2[:, held] = 0
            at = {k: v.reshape(-1)[j] for k, v in o.items() if k in ("val", "sign", "V", "g2")}
            l, sign = (np.stack([at[k], q[0][k], q[1][k]]) for k in ("val", "sign"))
            near = 1 / (1 + (guide * at["g2"] / 4) ** 2)  # small next to a zero; elsewhere the random direction is corrected to the exact gradient
            V = at["V"] - mean - g.K * near * (((l[1] - l[2]) / (2 * eps)) ** 2 - at["g2"])
            blocks = curvature(O[j], O1 - centre, O2 - centre, l, sign, eps, w[j], V, moves, g.K)
            r.update(f=F.mean(0), noise=F.T @ F / len(w) ** 2, S=(O * w[:, None]).T @ O / len(w), blocks=blocks, least=np.sqrt(np.where(moves, 6 * g.K, 0.37 * g.K)))
        r["t"] = (t1 - t0, time.time() - t1)
        pipe.send(r)
