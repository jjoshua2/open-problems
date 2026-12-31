"""Refit a dressed state: the state in front (theta), and optionally the reference inside the factor (phi) and the time T.
python joint.py start.npz out.npz iterations rate front|joint T(1e-3, first start only)
Metric and gradient are averaged over iterations (weight 1/6 for the newest), so each step uses about six batches."""
import os, sys, time
os.environ["XLA_FLAGS"] = "--xla_force_host_platform_device_count=4 --xla_cpu_multi_thread_eigen=false"
import numpy as np, jax, jax.numpy as jnp, fn, jstate as js, smooth, opt
from jax.flatten_util import ravel_pytree
pmap, C, N, K = opt.pmap, opt.C, opt.N, opt.C.K
if __name__ == "__main__":
    z = np.load(sys.argv[1]); out, its, rate, mode = sys.argv[2], int(sys.argv[3]), float(sys.argv[4]) * 1e-3, sys.argv[5]; joint = mode == "joint"; chains, draws, step = int(os.environ.get("CHAINS", 256)), int(os.environ.get("DRAWS", 8)), .13 if N == 26 else .10
    get = lambda p: {k: jnp.asarray(z[p + k], float) for k in js.init()}; Pt = get(""); Pr = get("ref_") if "ref_u" in z.files else get(""); th, un = ravel_pytree(Pt); ph, _ = ravel_pytree(Pr); n = len(th); x = z["x"]; x = x[np.random.default_rng(5).choice(len(x), chains, replace=len(x) < chains)]
    if "D" in z.files and z["D"].size: D = z["D"].copy()
    else: T = float(sys.argv[6]) * 1e-3; o, _ = smooth.engine(Pr, 30).ev(x); D = np.array([T, 5.93 * np.median(np.abs(o[:, 4] - np.median(o[:, 4]))), np.median(o[:, 4]), 2 * np.median(o[:, 3])])
    T0 = z["T0"].item() if "T0" in z.files else D[0]  # path length stays T0 / 2 while the strength T is refitted
    def act(p, T, y): o = js.local(C, un(p), y); q = js.local(C, un(p), y + js.drift(C, o["grad"], T0 / 2)); return T * D[1] * jnp.tanh((q["E"] - D[2]) / (1 + q["g2"] / D[3]) / D[1])
    GA = pmap(lambda q, x: jax.value_and_grad(lambda y: act(q[0], q[1], y))(x), 32); GO = pmap(jax.grad(lambda t, x: js.value(C, un(t), x)), 32); GR = pmap(lambda t, x, v: jax.grad(lambda t: jax.jvp(lambda y: js.value(C, un(t), y), (x,), (v,))[1])(t), 32)
    if joint: PO = pmap(jax.grad(lambda p, x, T: -act(p, T, x)), 32); PR = pmap(lambda p, x, v, T: jax.grad(lambda p: jax.jvp(lambda y: -act(p, T, y), (x,), (v,))[1])(p), 32)
    m = n + 1 + (n if joint else 0); Sa = fa = 0; norm = 0; hist = []; av = 0; cnt = 0; t0 = time.time(); q = np.concatenate([th, [np.log(D[0])], ph if joint else []])
    for it in range(its):
        th, T = q[:n], float(np.exp(q[n])); ph = q[n + 1:] if joint else ph; s, ref = smooth.engine(un(jnp.asarray(th)), 30), smooth.engine(un(jnp.asarray(ph)), 30); xs, a = fn.dvmc(s, [2, T0 / 2, D[1], D[2], D[3], 0., T], x, int(time.time()) % 10**7, 20, draws, 20, step, ref); x = xs[:, -1]; X = xs.reshape(-1, fn.H); Y = X.reshape(-1, N, 2)
        o, _ = s.ev(X); A, dA = GA((jnp.asarray(ph), T), Y); v = -dA; O = GO(jnp.asarray(th), Y); R = GR(jnp.asarray(th), Y, v); vv = (v * v).sum((1, 2)); O = np.c_[O, -A]; R = np.c_[R, vv]
        if joint: Ts = np.full(len(Y), T); O = np.c_[O, PO(jnp.asarray(ph), Y, Ts)]; R = np.c_[R, PR(jnp.asarray(ph), Y, v, Ts)]
        e = o[:, 4] + K * vv; md = np.median(e); ec = np.clip(e, md - 1100, md + 1100); Oc = O - O.mean(0); lo, hi = np.quantile(R, [.0005, .9995], axis=0); f = 2 * Oc.T @ (ec - ec.mean()) / len(e) + 2 * K * np.clip(R, lo, hi).mean(0); S = Oc.T @ Oc / len(e)
        w = 1 / min(it + 1, 6); Sa = (1 - w) * Sa + w * S; fa = (1 - w) * fa + w * f; d = np.sqrt(np.diag(Sa)) + 1e-12; dq = -np.linalg.solve(Sa / d[:, None] / d + 2e-3 * np.eye(m), fa / d) / d * rate; u = np.sqrt(dq @ Sa @ dq); dq *= min(1, .12 / u); q = q + dq
        hist.append((e.mean(), e.std())); c = e.reshape(chains, -1).mean(1); av = av + (q if it >= its // 2 else 0); cnt += it >= its // 2; r = av / cnt if cnt else q
        if it % 5 == 0 or it == its - 1: h = np.array(hist[-5:])[:, 0]; print(f"it {it:3d} last five {h.mean():10.1f} +- {c.std() / np.sqrt(chains) / np.sqrt(len(h)):.1f} sd {e.std():.0f} move {u:.3f} T {1e3 * np.exp(q[n]):.2f}e-3 [{time.time() - t0:.0f}s]", flush=True)
        D2 = D.copy(); D2[0] = np.exp(r[n]); np.savez(out, D=D2, T0=T0, hist=np.array(hist), x=x, **{k: np.asarray(v) for k, v in un(jnp.asarray(r[:n])).items()}, **{"ref_" + k: np.asarray(v) for k, v in un(jnp.asarray(r[n + 1:] if joint else ph)).items()})
