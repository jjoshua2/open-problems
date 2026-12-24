"""One cell in its own process: samples of psi^2 at given parameters, energy, gradient and curvature.  Single-threaded; joint.py runs several at a time."""

import os
import sys
import time


def serve(pipe, N, rs, chains, seed):
    os.environ.update(NE=str(N), RS=str(rs), OMP_NUM_THREADS="1", XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1")
    os.environ.pop("NU", None)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../fixed-node-26"))
    import numpy as np, jax, jax.numpy as jnp, fn, jstate as js, smooth, law

    C = js.Cell(N, rs)
    step = 0.13 * (26 / N) ** 0.55 * (30 / rs) ** 0.25
    x = fn.start(chains, seed)
    rng = np.random.default_rng(seed)
    val = lambda t, y: js.value(C, {k: t[law.START[k] : law.START[k] + law.SIZE[k]].reshape(law.SHAPE[k]) for k in law.ORDER}, y)
    grad = jax.jit(lambda t, Y: jax.lax.map(lambda y: jax.grad(val)(t, y), Y, batch_size=16))
    fields = ("f0", "fg", "fv", "ft", "fs")

    def argument(P, x, eps=1e-3):
        f = lambda e: smooth.engine({k: v * e if k in fields else v for k, v in P.items()}, rs).val(x)[:, 0]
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
        P = law.unflat(theta)
        r = {}
        if job.get("centre") is not None:  # put the median of the field's argument where the law wants it
            for _ in range(3):
                x = smooth.engine(P, rs).vmc(x, int(rng.integers(1 << 30)), burn // 3, 1, 1, step)[0][:, -1]
                theta[law.START["f0"]] += job["centre"] - np.median(argument(law.unflat(theta), x))
                P = law.unflat(theta)
        s = smooth.engine(P, rs)
        xs, o, acc = s.vmc(x, int(rng.integers(1 << 30)), burn, draws, thin, step)
        x = xs[:, -1]
        e = o[..., 4]
        a = argument(P, xs[:, -1])
        r.update(theta=theta, x=x, E=e.mean(), se=fn.mean_se(e)[1], sd=e.std(), acc=acc.mean(), flux=fn.mean_se(C.K * (-o[..., 2] - 2 * o[..., 3])), rhat=fn.rhat(e), arg=(np.median(a), a.std()),
                 half=(e[:, : draws // 2].mean(), e[:, draws // 2 :].mean()), kin=C.K * o[..., 3].mean(), tau=chains * draws * fn.mean_se(e)[1] ** 2 / e.var(), n=e.size, max=e.max())
        t1 = time.time()
        if job["curve"]:
            Y = xs.reshape(-1, N, 2)
            f_ = e.reshape(-1)
            j = np.arange(rng.integers(job["curve"]), len(Y), job["curve"])
            z = rng.normal(size=(len(j), N, 2))
            O = np.asarray(grad(theta, Y))
            R = np.asarray(grad(theta, Y[j] + 1e-3 * z) - grad(theta, Y[j] - 1e-3 * z)) / 2e-3
            md = np.median(f_)
            cut = 8 * np.median(np.abs(f_ - md))
            ec = np.clip(f_, md - cut, md + cut)
            O = np.clip(O, *np.quantile(O, [0.0005, 0.9995], axis=0))
            O = O - O.mean(0)
            cl = 8 * np.sqrt((R**2).mean(0))
            R = np.clip(R, -cl, cl)
            r.update(f=2 * O.T @ (ec - ec.mean()) / len(f_), S=O.T @ O / len(f_), G=C.K * R.T @ R / len(R), m=len(R), sdc=ec.std())
        r["t"] = (t1 - t0, time.time() - t1)
        pipe.send(r)
