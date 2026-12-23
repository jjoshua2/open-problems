"""Refit of a dressed state psi' = psi_theta exp(-T A[psi_phi]) by Newton steps with the kinetic curvature.
python newton.py start.npz out.npz rounds draws joint|alone [T in 1e-3, first dressing only]      env NE, RS, CHAINS

joint: theta, T and the positive part of phi.  The parameters that set the zeros (h, flow, orb) are shared by theta and phi, because the factor is steep at the zeros of phi.
FORM=cheap uses the factor of cheap.py (phi = pair functions and shells times the same determinant, no lap D), FORM=full the complete local energy of phi (jstate.py).

For log psi -> log psi + d.O the energy is E + d.f + d.G.d + ..., f = 2 cov(e, O) + 2 K <grad chi . grad O>, e = E_L + K |grad chi|^2, G = K <grad O grad O^T>,
so each round of samples at q_i estimates the optimum as q_i - G^-1 f_i / 2.  The next point is the mean of the estimates of the later rounds: all samples count,
and no mode is slow.  G comes from random directions; modes with G < MU <O^2> (excitation energy per electron below MU) are damped."""
import os, sys, time
os.environ["XLA_FLAGS"] = "--xla_force_host_platform_device_count=4 --xla_cpu_multi_thread_eigen=false"
import numpy as np, jax, jax.numpy as jnp, fn, jstate as js, smooth, cheap
from jax.flatten_util import ravel_pytree
from jax.sharding import NamedSharding, Mesh, PartitionSpec as PS
N, H, RS = fn.N, fn.H, float(os.environ.get("RS", 30)); C = js.Cell(N, RS); K = C.K; KEYS = tuple(js.init()); NODAL = ("h", "flow", "orb"); sh = NamedSharding(Mesh(np.array(jax.devices()), "d"), PS("d")); STEP = float(os.environ.get("STEP", .13 if N == 26 else .10)); MU = float(os.environ.get("MU", .37)) * K; SUB = int(os.environ.get("SUB", 24)); EFF = .8
def pmap(q, bs=16):
    F = jax.jit(lambda p, Y, *a: jax.vmap(lambda *Z: jax.lax.map(lambda z: jax.vmap(lambda *u: q(p, *u))(*z), Z))(Y, *a))
    def run(p, X, *a):
        n = len(X); m = -(-n // (4 * bs)) * 4 * bs; pad = lambda z: np.concatenate([z, z[:m - n]]) if m > n else z; r = lambda z: jax.device_put(pad(np.asarray(z)).reshape(4, -1, bs, *z.shape[1:]), sh)
        return jax.tree.map(lambda z: np.asarray(z).reshape(m, *z.shape[3:])[:n], F(p, r(X), *[r(z) for z in a]))
    return run
def dressing(o): e = o[..., 4]; sd = 1.4826 * np.median(np.abs(e - np.median(e))); return np.array([4 * sd, np.median(e), 2 * np.median(o[..., 3])])  # cap, centre, fade
FORM = os.environ.get("FORM", "full"); PRE = "phi_" if FORM == "cheap" else "ref_"; PK = tuple(cheap.PHI) if FORM == "cheap" else KEYS
def load(f, T=None):
    """parameters of the state in front and inside the factor, D = [T, w, m, c], path length T0 (the drift lasts T0 / 2), positions.  Without a stored factor of this form: a first one from the front's own samples"""
    z = np.load(f); g = lambda p, ks: {k: np.asarray(z[p + k], float) for k in ks}; Pt = g("", KEYS); own = PRE + "u" in z.files; Pr = g(PRE if own else "ref_" if "ref_u" in z.files else "", PK); D = z["D"].copy() if own else None; x = z["x"] if "x" in z.files else None
    if D is None and T: D = np.concatenate([[T], dressing(factor_energy(Pt, Pr, x))])
    return Pt, Pr, D, (float(z["T0"]) if own else D[0] if D is not None else 0.), x
def factor_energy(Pt, Pr, x):
    """columns 3 and 4 as in State.ev: |grad log phi|^2 and the energy the factor is built from"""
    if FORM == "full": return smooth.engine(Pr, RS).ev(x)[0]
    o = np.zeros((len(x), 5)); q = fn.cheap_eval(smooth.engine(Pt, RS), cheap.pack(C, Pt, Pr), [1, 0., 1., 0., 1., 0.], x)[0]; o[:, 4], o[:, 3] = q[:, 0], q[:, 1]; return o
def save(f, Pt, Pr, D, T0, x, **kw): np.savez(f, x=x, **kw, **{k: np.asarray(v) for k, v in Pt.items()}, **(dict(D=D, T0=T0, **{PRE + k: np.asarray(v) for k, v in Pr.items()}) if D is not None else {}))
def tw(D, T0): return [2, T0 / 2, D[1], D[2], D[3], 0., D[0]]
def sample(Pt, Pr, D, T0, x, seed, burn, draws, thin=3, sub=None):
    """positions from psi'^2, E_L of the state in front, acceptances"""
    s = smooth.engine(Pt, RS); sub = sub or SUB
    if D is None: xs, o, a = s.vmc(x, seed, 24 * burn, draws, thin * sub, STEP); return xs, o, [a.mean()]
    xs, a = fn.svmc(s, tw(D, T0), x, seed, burn, draws, thin, STEP, smooth.engine(Pr, RS), sub) if FORM == "full" else fn.cheap_svmc(s, cheap.pack(C, Pt, Pr), tw(D, T0), x, seed, burn, draws, thin, STEP, sub); return xs, s.ev(xs)[0].reshape(*xs.shape[:2], -1), a.mean(0)
def factor(D, T0):
    """A(x_mid) as a function of (front, inside, positions)"""
    def A(Pt, Pr, y):
        f = (lambda y: (lambda r: (r["grad"], r["E"], r["g2"]))(js.local(C, Pr, y))) if FORM == "full" else (lambda y: (lambda r: (r["grad"], r["B"], r["g2"]))(cheap.forces(C, Pt, Pr, y, False)))
        g, e, g2 = f(y)
        if T0: _, e, g2 = f(y + js.drift(C, g, T0 / 2))
        return D[1] * jnp.tanh((e - D[2]) / (1 + g2 / D[3]) / D[1])
    return A
if __name__ == "__main__":
    out, rounds, draws, mode = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]; ch = int(os.environ.get("CHAINS", 256)); Pt, Pr, D, T0, x = load(sys.argv[1], float(sys.argv[6]) * 1e-3 if len(sys.argv) > 6 else None); alone = mode == "alone"
    if alone: D = None
    th, un = ravel_pytree({k: jnp.asarray(v) for k, v in Pt.items()}); n = len(th); th = np.asarray(th); ph, uf = ravel_pytree({k: jnp.asarray(v) for k, v in Pr.items()}); ph = np.asarray(ph); npy = lambda P: {k: np.asarray(v) for k, v in P.items()}
    x = fn.start(ch, 77) if x is None else x[np.random.default_rng(5).choice(len(x), ch, replace=len(x) < ch)]; nod = np.asarray(ravel_pytree({k: np.full(np.shape(v), float(k in NODAL)) for k, v in Pt.items()})[0]) > 0
    # q = (theta, T, own parameters of phi); inner(q) = arguments of the factor as one vector (front, inside); join = derivative with respect to q from those with respect to theta, the factor's arguments and T
    if FORM == "full": own = ~nod; inner = lambda q: np.r_[q[:n], np.where(nod, q[:n], np.r_[0., q[n + 1:]][np.cumsum(own) * own])]; join = lambda a, b, T, t: np.c_[a - T * (b[:, :n] + b[:, n:] * nod), t, -T * b[:, n:][:, own]]
    else: own = np.ones(len(ph), bool); inner = lambda q: np.r_[q[:n], q[n + 1:]]; join = lambda a, b, T, t: np.c_[a - T * b[:, :n], t, -T * b[:, n:]]
    # parameter gradients at x + h v and x - h v: their mean is O, their difference v . grad O (checked against exact derivatives: 8e-6 median)
    pair = lambda F, p, Y, v: (lambda a, b: (.5 * (a + b), (a - b) / (2 * EPS)))(F(p, Y + EPS * v), F(p, Y - EPS * v)); EPS = 1e-3; GO = pmap(jax.grad(lambda t, y: js.value(C, un(t), y)))
    if not alone:
        F = factor(D, T0); A = lambda p, y: F(un(p[:n]), uf(p[n:]), y); GA = pmap(lambda p, x: jax.value_and_grad(lambda y: A(p, y))(x)); PO = pmap(jax.grad(A))
    q = th if alone else np.concatenate([th, [D[0]], ph[own]]); m = len(q); G = S = nz = 0; hist = []; t0 = time.time(); rng = np.random.default_rng(int(time.time()))
    for it in range(rounds):
        Pt = npy(un(jnp.asarray(q[:n]))); Pr = None if alone else npy(uf(jnp.asarray(inner(q)[n:]))); T = 0 if alone else q[n]; xs, o, acc = sample(Pt, Pr, None if alone else [T, *D[1:]], T0, x, int(time.time()) % 10**7, 6, draws); X = xs.reshape(-1, H); o = o.reshape(-1, 6)
        x = xs[:, -1]; Y = X.reshape(-1, N, 2); tj = jnp.asarray(q[:n]); ts = time.time() - t0
        if alone: z = rng.normal(size=Y.shape); O, Rz = pair(GO, tj, Y, z); Rv = np.zeros_like(Rz); e = o[:, 4]
        else:
            pj = jnp.asarray(inner(q)); a_, dA = GA(pj, Y); v = -T * dA; vv = (v * v).sum((1, 2)); e = o[:, 4] + K * vv; ev = 1 if it < 3 else 4; j = np.arange(it % ev, len(Y), ev); z = rng.normal(size=(len(j), N, 2))  # curvature needs many samples early, few later
            (O, Rv), (Op, Rp) = pair(GO, tj, Y, v), pair(PO, pj, Y, v); O, Rv = join(O, Op, T, -a_), join(Rv, Rp, T, vv / T); Rz = join(pair(GO, tj, Y[j], z)[1], pair(PO, pj, Y[j], z)[1], T, -(z * dA[j]).sum((1, 2)))
        md = np.median(e); cut = 8 * np.median(np.abs(e - md)); ec = np.clip(e, md - cut, md + cut); Oc = O - O.mean(0); lo, hi = np.quantile(Rv, [.0005, .9995], axis=0); f = 2 * Oc.T @ (ec - ec.mean()) / len(e) + 2 * K * np.clip(Rv, lo, hi).mean(0)
        cl = 8 * np.sqrt((Rz**2).mean(0)); Rz = np.clip(Rz, -cl, cl); w = len(Rz) / (nz + len(Rz)); nz += len(Rz); G = (1 - w) * G + w * K * Rz.T @ Rz / len(Rz); w = 1 / (it + 1); S = (1 - w) * S + w * Oc.T @ Oc / len(e); hist.append((q.copy(), f, e.mean(), e.std(), ec.std()))
        # modes of the curvature: U'GU = 1, U'SU = 1/omega.  Step along a mode only as far as it stands out of the noise sigma^2 / (n omega) of its estimate.
        d = np.sqrt(np.diag(G)) + 1e-12; M = (G + MU * S) / d[:, None] / d + 2 * m / nz * np.eye(m); l, V = np.linalg.eigh(M); U = V / np.sqrt(l) / d[:, None]; k = max(0, min(it, int(.4 * (it + 1)))); ho = hist[k:]; Mi = (M * d[:, None]) * d
        a = np.mean([U.T @ (Mi @ (h[0] - q)) - .5 * U.T @ h[1] for h in ho], 0); nv = np.mean([h[4]**2 for h in ho]) * np.einsum("ik,ij,jk->k", U, S, U) / (EFF * len(e) * len(ho)); sk = np.clip(1 - 1.5 * nv / np.maximum(a * a, 1e-30), 0, 1); dq = U @ (sk * a); u = np.sqrt(dq @ S @ dq); lim = min(1, .25 / u, np.sqrt(K / max(dq @ G @ dq, 1e-9))) if u > 0 else 0; gain = -(sk * (2 - sk) * a * a).sum() + 0.
        c = e.reshape(ch, -1).mean(1); E = np.array([h[2] for h in hist[k:]]); print(f"round {it:2d} E {e.mean():9.1f} +- {c.std() / np.sqrt(ch):.1f} sd {e.std():.0f}  mean from round {k} {E.mean():9.1f} +- {c.std() / np.sqrt(ch * len(E)):.1f}  move {u:.3f} modes {(sk > 0).sum()}/{m} model gain {gain:.1f}" + ("" if alone else f" T {1e3 * q[n]:.2f}e-3") + " acc " + " ".join("%.2f" % v for v in acc) + f" [{ts:.0f}/{time.time() - t0:.0f}s]", flush=True)
        q = q + lim * dq; save(out, npy(un(jnp.asarray(q[:n]))), None if alone else npy(uf(jnp.asarray(inner(q)[n:]))), None if alone else np.array([q[n], *D[1:]]), T0, x, hist=np.array([h[2:4] for h in hist]))
