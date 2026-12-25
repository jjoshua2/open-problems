"""One cell in its own process: samples, energy, gradient and curvature at given parameters.  Single-threaded; joint.py runs several at a time.

For a fit the samples come from psi^2 (1 + |grad log|D||^2 / b), which visits the zeros more often, and carry weights; the curvature for the parameters that move the
zeros is the direct one (research/fixed-node-26/newton.py: curvature).  It is returned in blocks, whose scatter tells its error.  Energies in tests come from psi^2."""

import os
import sys
import time


def serve(pipe, N, rs, chains, seed):
    flags = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
    os.environ.update(NE=str(N), RS=str(rs), OMP_NUM_THREADS="1", XLA_FLAGS=flags)
    os.environ.pop("NU", None)
    os.environ.pop("STEP", None)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../fixed-node-26"))
    import numpy as np, jax, jax.numpy as jnp

    jax.devices()  # before newton.py asks for four of them
    import fn, jstate as js, law, newton as nw, smooth

    C, K, step = nw.C, nw.K, nw.STEP
    x = fn.start(chains, seed)
    rng = np.random.default_rng(seed)
    val = lambda t, y: js.value(C, {k: t[law.START[k] : law.START[k] + law.SIZE[k]].reshape(law.SHAPE[k]) for k in law.ORDER}, y)
    grad_ = jax.jit(lambda t, Y: jax.lax.map(lambda y: jax.grad(val)(t, y), Y, batch_size=16))
    grad = lambda t, Y: np.asarray(grad_(t, Y))
    fields = ("f0", "fg", "fv", "ft", "fs")
    moves = np.concatenate([np.full(law.SIZE[k], k in nw.NODAL) for k in law.ORDER])
    fade = None

    def argument(P, x, eps=1e-3):
        f = lambda e: smooth.engine({k: v * e if k in fields else v for k, v in P.items()}, rs).val(x)[:, 0]
        return (f(eps) - f(0)) / eps

    seed_ = lambda: int(rng.integers(1 << 30))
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
        if job.get("centre") is not None:  # put the median of the field's argument where the law wants it
            for _ in range(3):
                x = smooth.engine(P, rs).vmc(x, seed_(), burn // 3, 1, 1, step)[0][:, -1]
                theta[law.START["f0"]] += job["centre"] - np.median(argument(law.unflat(theta), x))
                P = law.unflat(theta)
        s = smooth.engine(P, rs)
        own = {k: P[k] for k in nw.OWN}
        if job["curve"]:
            x = s.vmc(x, seed_(), burn, 1, 1, step)[0][:, -1]
            if fade is None:
                fade = nw.dressing(*nw.plain_statistics(P, x[:, None]))[0][3]
            D = nw.plain(fade)
            sub = 8
            xs, o, acc = nw.sample(P, own, D, 0.0, x, seed_(), 2, draws, max(1, round(thin / sub)), sub, guided=True)
            W = nw.weights(P, own, D, 0.0, xs)
        else:
            xs, o, acc = s.vmc(x, seed_(), burn, draws, thin, step)
            W = np.ones(xs.shape[:2])
        x = xs[:, -1]
        e = o[..., 4]
        a = argument(P, x)
        mean, se = fn.weighted(e, W)
        half = [float((e * W)[:, h].sum() / W[:, h].sum()) for h in (slice(0, draws // 2), slice(draws // 2, None))]
        r = dict(theta=theta, x=x, E=mean, se=se, sd=np.sqrt((W * (e - mean) ** 2).sum() / W.sum()), acc=np.mean(acc), flux=fn.weighted(K * (-o[..., 2] - 2 * o[..., 3]), W), rhat=fn.rhat(e),
                 arg=(np.median(a), a.std()), half=half, kin=K * (o[..., 3] * W).sum() / W.sum(), n=e.size, max=e.max())
        t1 = time.time()
        if job["curve"]:
            Y, w, e = xs.reshape(-1, N, 2), W.reshape(-1), e.reshape(-1)
            w = w / w.mean()
            near = 1 / (1 + ((1 / W.reshape(-1) - 1) / 4) ** 2)
            O = grad(theta, Y)
            centre = w @ O / len(e)
            O = O - centre
            F = 2 * (w * (e - mean))[:, None] * O
            j = np.arange(rng.integers(job["curve"]), len(Y), job["curve"])
            z = rng.normal(size=(len(j), N, 2))
            eps = 1e-3
            around = [Y[j], Y[j] + eps * z, Y[j] - eps * z]
            l, sign, _ = np.stack([nw.value(P, own, D, 0.0, v.reshape(len(j), -1)) for v in around], 1)
            t = o.reshape(len(e), -1)[j]
            V = t[:, 4] + K * (t[:, 2] + t[:, 3]) - mean - K * near[j] * (((l[1] - l[2]) / (2 * eps)) ** 2 - t[:, 3])
            blocks = nw.curvature(O[j], *(grad(theta, v) - centre for v in around[1:]), l, sign, eps, w[j], V, moves, blocks=8)
            r.update(f=F.mean(0), noise=F.T @ F / len(e) ** 2, S=(O * w[:, None]).T @ O / len(e), blocks=blocks, least=np.sqrt(np.where(moves, 6 * K, 0.37 * K)))
        r["t"] = (t1 - t0, time.time() - t1)
        pipe.send(r)
