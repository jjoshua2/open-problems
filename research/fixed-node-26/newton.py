"""Refit of a dressed state psi' = psi_theta exp(-T A[psi_phi]) by Newton steps with the kinetic curvature.
python newton.py start.npz out.npz rounds draws front|joint|alone [T in 1e-3, first dressing only]      env NE, RS, CHAINS

For log psi -> log psi + d.O the energy is E + d.f + d.G.d + ..., f = 2 cov(e, O) + 2 K <grad chi . grad O>, e = E_L + K |grad chi|^2, G = K <grad O grad O^T>,
so each round of samples at q_i estimates the optimum as q_i - G^-1 f_i / 2.  The next point is the mean of the estimates of the later rounds: all samples count,
and no mode is slow.  G comes from random directions; modes with G < MU <O^2> (excitation energy below MU uHa/e) are damped."""
import os, sys, time
os.environ["XLA_FLAGS"] = "--xla_force_host_platform_device_count=4 --xla_cpu_multi_thread_eigen=false"
import numpy as np, jax, jax.numpy as jnp, fn, jstate as js, smooth
from jax.flatten_util import ravel_pytree
from jax.sharding import NamedSharding, Mesh, PartitionSpec as PS
N, H, RS = fn.N, fn.H, float(os.environ.get("RS", 30)); C = js.Cell(N, RS); K = C.K; KEYS = tuple(js.init()); sh = NamedSharding(Mesh(np.array(jax.devices()), "d"), PS("d")); STEP = float(os.environ.get("STEP", .13 if N == 26 else .10)); MU = float(os.environ.get("MU", 8)); SUB = int(os.environ.get("SUB", 24)); EFF = .8
def pmap(q, bs=16):
    F = jax.jit(lambda p, Y, *a: jax.vmap(lambda *Z: jax.lax.map(lambda z: jax.vmap(lambda *u: q(p, *u))(*z), Z))(Y, *a))
    def run(p, X, *a):
        n = len(X); m = -(-n // (4 * bs)) * 4 * bs; pad = lambda z: np.concatenate([z, z[:m - n]]) if m > n else z; r = lambda z: jax.device_put(pad(np.asarray(z)).reshape(4, -1, bs, *z.shape[1:]), sh)
        return jax.tree.map(lambda z: np.asarray(z).reshape(m, *z.shape[3:])[:n], F(p, r(X), *[r(z) for z in a]))
    return run
def dressing(o): e = o[..., 4]; sd = 1.4826 * np.median(np.abs(e - np.median(e))); return np.array([4 * sd, np.median(e), 2 * np.median(o[..., 3])])  # cap, centre, fade
def load(f, T=None):
    """parameters of the state in front and of the reference, D = [T, w, m, c], path length T0, positions"""
    z = np.load(f); g = lambda p: {k: np.asarray(z[p + k], float) for k in KEYS}; Pt = g(""); Pr = g("ref_") if "ref_u" in z.files else g(""); D = z["D"].copy() if "D" in z.files and z["D"].size else None; x = z["x"] if "x" in z.files else None
    if D is None and T: o, _ = smooth.engine(Pr, RS).ev(x); D = np.concatenate([[T], dressing(o)])
    return Pt, Pr, D, (float(z["T0"]) if "T0" in z.files else D[0] if D is not None else 0.), x
def save(f, Pt, Pr, D, T0, x, **kw): np.savez(f, x=x, **kw, **{k: np.asarray(v) for k, v in Pt.items()}, **(dict(D=D, T0=T0, **{"ref_" + k: np.asarray(v) for k, v in Pr.items()}) if D is not None else {}))
def tw(D, T0): return [2, T0 / 2, D[1], D[2], D[3], 0., D[0]]
def factor(D, T0, un=lambda p: p):
    """A(x_mid) of the reference"""
    def A(p, y): p = un(p); o = js.local(C, p, y); q = js.local(C, p, y + js.drift(C, o["grad"], T0 / 2)); return D[1] * jnp.tanh((q["E"] - D[2]) / (1 + q["g2"] / D[3]) / D[1])
    return A
if __name__ == "__main__":
    out, rounds, draws, mode = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]; ch = int(os.environ.get("CHAINS", 256)); Pt, Pr, D, T0, x = load(sys.argv[1], float(sys.argv[6]) * 1e-3 if len(sys.argv) > 6 else None); alone = mode == "alone"; joint = mode == "joint"
    if alone: D = None
    th, un = ravel_pytree({k: jnp.asarray(v) for k, v in Pt.items()}); ph, _ = ravel_pytree({k: jnp.asarray(v) for k, v in Pr.items()}); n = len(th); th, ph = np.asarray(th), np.asarray(ph)
    x = fn.start(ch, 77) if x is None else x[np.random.default_rng(5).choice(len(x), ch, replace=len(x) < ch)]; pt = lambda t: {k: np.asarray(v) for k, v in un(jnp.asarray(t)).items()}
    # parameter gradients at x + h v and x - h v: their mean is O, their difference v . grad O (checked against exact derivatives: 8e-6 median)
    pair = lambda F, p, Y, v: (lambda a, b: (.5 * (a + b), (a - b) / (2 * EPS)))(F(p, Y + EPS * v), F(p, Y - EPS * v)); EPS = 1e-3; GO = pmap(jax.grad(lambda t, y: js.value(C, un(t), y)))
    if not alone:
        A = factor(D, T0, un); GA = pmap(lambda p, x: jax.value_and_grad(lambda y: A(p, y))(x)); PO = pmap(jax.grad(A))
    q = th if alone else np.concatenate([th, [D[0]], ph if joint else []]); m = len(q); G = S = nz = 0; hist = []; t0 = time.time(); rng = np.random.default_rng(int(time.time())); burn = 6
    for it in range(rounds):
        s = smooth.engine(pt(q[:n]), RS)
        if alone: xs, o, a = s.vmc(x, int(time.time()) % 10**7, 120, draws, 72, STEP); acc = [a.mean()]; X = xs.reshape(-1, H); o = o.reshape(-1, 6)
        else: T = q[n]; ref = smooth.engine(pt(q[n + 1:] if joint else ph), RS); xs, a = fn.svmc(s, tw([T, *D[1:]], T0), x, int(time.time()) % 10**7, burn, draws, 3, STEP, ref, SUB); acc = a.mean(0); X = xs.reshape(-1, H); o, _ = s.ev(X)
        x = xs[:, -1]; Y = X.reshape(-1, N, 2); tj = jnp.asarray(q[:n]); ts = time.time() - t0
        if alone: z = rng.normal(size=Y.shape); O, Rz = pair(GO, tj, Y, z); Rv = np.zeros_like(Rz); e = o[:, 4]
        else:
            pj = jnp.asarray(q[n + 1:] if joint else ph); a_, dA = GA(pj, Y); v = -T * dA; vv = (v * v).sum((1, 2)); e = o[:, 4] + K * vv; ev = 1 if it < 3 else 4; j = np.arange(it % ev, len(Y), ev); z = rng.normal(size=(len(j), N, 2))  # curvature needs many samples early, few later
            O, Rv = pair(GO, tj, Y, v); O = np.c_[O, -a_]; Rv = np.c_[Rv, vv / T]; Rz = np.c_[pair(GO, tj, Y[j], z)[1], -(z * dA[j]).sum((1, 2))]
            if joint: r = pair(PO, pj, Y, v); O = np.c_[O, -T * r[0]]; Rv = np.c_[Rv, -T * r[1]]; Rz = np.c_[Rz, -T * pair(PO, pj, Y[j], z)[1]]
        md = np.median(e); ec = np.clip(e, md - 1100, md + 1100); Oc = O - O.mean(0); lo, hi = np.quantile(Rv, [.0005, .9995], axis=0); f = 2 * Oc.T @ (ec - ec.mean()) / len(e) + 2 * K * np.clip(Rv, lo, hi).mean(0)
        cl = 8 * np.sqrt((Rz**2).mean(0)); Rz = np.clip(Rz, -cl, cl); w = len(Rz) / (nz + len(Rz)); nz += len(Rz); G = (1 - w) * G + w * K * Rz.T @ Rz / len(Rz); w = 1 / (it + 1); S = (1 - w) * S + w * Oc.T @ Oc / len(e); hist.append((q.copy(), f, e.mean(), e.std(), ec.std()))
        # modes of the curvature: U'GU = 1, U'SU = 1/omega.  Step along a mode only as far as it stands out of the noise sigma^2 / (n omega) of its estimate.
        d = np.sqrt(np.diag(G)) + 1e-12; M = (G + MU * S) / d[:, None] / d + 2 * m / nz * np.eye(m); l, V = np.linalg.eigh(M); U = V / np.sqrt(l) / d[:, None]; k = max(0, min(it, int(.4 * (it + 1)))); ho = hist[k:]; Mi = (M * d[:, None]) * d
        a = np.mean([U.T @ (Mi @ (h[0] - q)) - .5 * U.T @ h[1] for h in ho], 0); nv = np.mean([h[4]**2 for h in ho]) * np.einsum("ik,ij,jk->k", U, S, U) / (EFF * len(e) * len(ho)); sk = np.clip(1 - 1.5 * nv / np.maximum(a * a, 1e-30), 0, 1); dq = U @ (sk * a); u = np.sqrt(dq @ S @ dq); lim = min(1, .25 / u, np.sqrt(20 / max(dq @ G @ dq, 1e-9))) if u > 0 else 0; gain = -(sk * (2 - sk) * a * a).sum() + 0.
        c = e.reshape(ch, -1).mean(1); E = np.array([h[2] for h in hist[k:]]); print(f"round {it:2d} E {e.mean():9.1f} +- {c.std() / np.sqrt(ch):.1f} sd {e.std():.0f}  mean from round {k} {E.mean():9.1f} +- {c.std() / np.sqrt(ch * len(E)):.1f}  move {u:.3f} modes {(sk > 0).sum()}/{m} model gain {gain:.1f}" + ("" if alone else f" T {1e3 * q[n]:.2f}e-3") + " acc " + " ".join("%.2f" % v for v in acc) + f" [{ts:.0f}/{time.time() - t0:.0f}s]", flush=True)
        q = q + lim * dq; D2 = None if alone else np.array([q[n], *D[1:]]); save(out, pt(q[:n]), None if alone else pt(q[n + 1:] if joint else ph), D2, T0, x, hist=np.array([h[2:4] for h in hist]))
