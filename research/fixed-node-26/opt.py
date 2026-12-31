"""Stochastic reconfiguration for the smooth state, alone (T = 0) or underneath the local-energy factor.
python opt.py start out iterations rate [T in 1e-3]   (NE = electrons; start = 'poly' or an npz)
Sampling in C++, parameter derivatives in JAX.  Energy gradient of the dressed state from E_L + K|grad chi|^2, chi = -T A, without second derivatives of chi:
dE/dtheta = 2 cov(E_L + K|grad chi|^2, O) + 2 K <grad chi . grad O>,  O = d log psi_theta / d theta.
psi' = psi_theta exp(-T A[phi]): the reference phi inside the factor stays at the starting state (or argument 6)."""
import os, sys, time
os.environ["XLA_FLAGS"] = "--xla_force_host_platform_device_count=4 --xla_cpu_multi_thread_eigen=false"
import numpy as np, jax, jax.numpy as jnp, fn, jstate as js, smooth
from jax.flatten_util import ravel_pytree
from jax.sharding import NamedSharding, Mesh, PartitionSpec as PS
B = os.environ.get("BANKS", "/home/user/banks"); N = fn.N; C = js.Cell(N, 30); sh = NamedSharding(Mesh(np.array(jax.devices()), "d"), PS("d"))
def pmap(q, bs=16):
    def run(p, X, *a):
        r = lambda z: jax.device_put(np.asarray(z).reshape(4, -1, bs, *z.shape[1:]), sh); g = F(p, r(X), *[r(z) for z in a]); return jax.tree.map(lambda z: np.asarray(z).reshape(len(X), *z.shape[3:]), g)
    F = jax.jit(lambda p, Y, *a: jax.vmap(lambda *Z: jax.lax.map(lambda z: jax.vmap(lambda *u: q(p, *u))(*z), Z))(Y, *a)); return run
if __name__ == "__main__":
    start, out, its, rate = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]) * 1e-3; T = float(sys.argv[5]) * 1e-3 if len(sys.argv) > 5 else 0.; chains, draws = 256, int(os.environ.get("DRAWS", 8)); step = .13 if N == 26 else .10
    if start == "poly": import base42; P = smooth.from_polynomials(fn.load("nodes/params-26_30.npz") if N == 26 else base42.state(0), fn.L); D = None
    else: z = np.load(start); P = {k: z[k] for k in js.init()}; D = z["D"] if "D" in z.files and z["D"].size else None
    th, un = ravel_pytree({k: jnp.asarray(v, float) for k, v in P.items()}); un_ = un; n = len(th)
    if T:  # the factor keeps the reference state it was built from
        zr = np.load(sys.argv[6] if len(sys.argv) > 6 else start); Pr = {k: jnp.asarray(zr["ref_" + k] if "ref_" + k in zr.files else zr[k]) for k in js.init()}; ref = smooth.engine(Pr, 30); GA = pmap(lambda q, x: jax.grad(lambda y: js.action(C, Pr, dict(T=q[0], w=q[1], m=q[2], c=q[3]), y))(x), 32)
        GO = pmap(jax.grad(lambda t, x: js.local(C, un(t), x)["val"])); gm = lambda t, x, v: jax.grad(lambda t: jax.jvp(lambda y: js.value(C, un(t), y), (x,), (v,))[1])(t); GR = pmap(gm)
    else: G = pmap(jax.grad(lambda t, x: js.local(C, un(t), x)["val"]))
    x = fn.start(chains, 77); s = smooth.engine(un(th), 30); x = s.vmc(x, 1, 3000, 1, 1, step)[0][:, 0]; hist = []; t0 = time.time(); avg = 0; cnt = 0
    for it in range(its):
        s = smooth.engine(un(th), 30); X = None
        if T:
            if D is None: o, _ = ref.ev(np.load(sys.argv[6] if len(sys.argv) > 6 else start)["x"]); sd = 1.4826 * np.median(np.abs(o[:, 4] - np.median(o[:, 4]))); D = np.array([T, 4 * sd, np.median(o[:, 4]), 2 * np.median(o[:, 3])])
            tw = [2, T / 2, D[1], D[2], D[3], 0., T]; xs, a = fn.dvmc(s, tw, x, 1000 + it, 40, draws, 20, step, ref); x = xs[:, -1]; X = xs.reshape(-1, fn.H); o, _ = s.ev(X); Y = X.reshape(-1, N, 2); v = -GA(jnp.asarray(D), Y); O = GO(th, Y); R = GR(th, Y, v); e = o[:, 4] + C.K * (v * v).sum((1, 2))
        else: xs, o, a = s.vmc(x, 1000 + it, 40, draws, 20, step); x = xs[:, -1]; X = xs.reshape(-1, fn.H); O = G(th, X.reshape(-1, N, 2)); e = o[..., 4].ravel(); R = np.zeros((1, n))
        m, sd = np.median(e), e.std(); ec = np.clip(e, m - 6 * 180, m + 6 * 180); Oc = O - O.mean(0); f = 2 * Oc.T @ (ec - ec.mean()) / len(e) + 2 * C.K * np.clip(R, *np.quantile(R, [.0005, .9995], axis=0)).mean(0) * (1 if T else 0)
        S = Oc.T @ Oc / len(e); d = np.sqrt(np.diag(S)) + 1e-12; S = S / d[:, None] / d; dt = -np.linalg.solve(S + 1e-3 * np.eye(n), f / d) / d * rate; q = np.sqrt(dt @ (Oc.T @ (Oc @ dt)) / len(e)); dt *= min(1, .15 / q); th = th + dt; hist.append((e.mean(), sd)); c = e.reshape(chains, -1).mean(1)
        if it >= its // 2: avg = avg + th; cnt += 1
        if it % max(1, its // 12) == 0 or it == its - 1: print(f"it {it:3d} E {e.mean():10.1f} +- {c.std()/np.sqrt(chains):.1f} sd {sd:.0f} step {q:.3f} acc {a.mean():.2f} [{time.time()-t0:.0f}s]", flush=True)
        np.savez(out, D=D if T else np.zeros(0), hist=np.array(hist), x=x, **({"ref_" + k: np.asarray(v) for k, v in Pr.items()} if T else {}), **{k: np.asarray(v) for k, v in un(avg / cnt if cnt else th).items()})
