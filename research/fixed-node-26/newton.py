"""Refit of psi' = psi_theta exp(-T A[phi]) by Newton steps with the kinetic curvature.

    python newton.py start.npz out.npz rounds draws alone|joint        env NE, RS, CHAINS, STEP, FIX, HYPER, SUB, MU

A = u / (1 + |g|^2 / c + (u / w)^2) at x_mid = x + K T0 g(x) / (1 + |g(x)|^2 / c2), u = E_phi - m, g = grad log phi (mover.h, s = 1).
alone: psi_theta without the factor.  joint: theta, T, the positive part of phi and the factor's T0 and m.  The parameters that set the zeros (h, flow, orb) are shared by theta and
phi, because the factor is steep at the zeros of phi.  The cap w and the fades c, c2 are held (HYPER=1 frees them, HYPER=0 holds T0 and m too): the energy hardly depends on them,
but steep values give rare huge local energies.  FIX: names of parameters of the front to hold.

For log psi -> log psi + d.O the energy is E + d.f + d.G.d + ..., f = 2 cov(E_L, O), G = K <grad O grad O^T>, so each round of samples at q_i estimates the optimum as q_i - G^-1 f_i / 2.
The next point is the mean of the estimates of the later rounds: all samples count, and no mode is slow.  G comes from random directions; modes with G < MU <O^2> (excitation energy
per electron below MU) are damped.  E_L is the exact local energy of psi': its spread is half that of E_theta + K |grad chi|^2, so a round is worth four.
"""

import os, sys, time

os.environ["XLA_FLAGS"] = "--xla_force_host_platform_device_count=4 --xla_cpu_multi_thread_eigen=false"
import numpy as np, jax, jax.numpy as jnp, fn, jstate as js, smooth, cheap
from jax.flatten_util import ravel_pytree
from jax.sharding import NamedSharding, Mesh, PartitionSpec

env = lambda name, default: float(os.environ.get(name, default))
N, H, RS = fn.N, fn.H, env("RS", 30)
C = js.Cell(N, RS, fn.U)
K = C.K
STEP = env("STEP", 0.13 * (26 / N) ** 0.55 * (30 / RS) ** 0.25)
MU, SUB, EFF = (
    env("MU", 0.37) * K,
    int(env("SUB", 24)),
    0.8,
)  # damping, cheap moves per test of the factor, effective share of independent samples
KEYS = tuple(js.init())
NODAL = ("h", "flow", "orb")
OWN = tuple(k for k in KEYS if k not in NODAL)  # OWN: parameters phi has for itself
SET = ("T0", "m", "w", "c", "c2")
NS = len(SET)

devices = NamedSharding(Mesh(np.array(jax.devices()), "d"), PartitionSpec("d"))


def pmap(q, bs=16):
    """q(p, y, ...) for many configurations y on all cores"""
    F = jax.jit(lambda p, *a: jax.vmap(lambda *Z: jax.lax.map(lambda z: jax.vmap(lambda *u: q(p, *u))(*z), Z))(*a))

    def run(p, *a):
        n = len(a[0])
        m = -(-n // (4 * bs)) * 4 * bs
        put = lambda z: jax.device_put(np.asarray(z)[np.arange(m) % n].reshape(4, -1, bs, *z.shape[1:]), devices)
        return jax.tree.map(lambda z: np.asarray(z).reshape(m, *z.shape[3:])[:n], F(p, *map(put, a)))

    return run


# ---------------------------------------------------------------- states and files
def whole(Pt, Pr):
    """phi as a complete state: the zeros of the front, its own positive part"""
    return {**{k: Pt[k] for k in NODAL}, **Pr}


def load(f):
    """front, positive part of phi, D = [T, w, m, c, c2], T0, positions (None where the file has none)"""
    z = np.load(f)
    x = z["x"] if "x" in z.files else None
    Pt = {k: np.asarray(z[k], float) for k in KEYS}
    if "D" not in z.files or not z["D"].size:
        return Pt, {k: Pt[k].copy() for k in OWN}, None, 0.0, x
    D = z["D"].copy()
    Pr = {k: np.asarray(z["phi_" + k], float) for k in OWN}
    if D[1] > 0:
        D = np.array(
            [D[0], -(3**0.5) * D[1], D[2], D[3], 1.4 * D[3]]
        )  # files of the first form, A = w tanh(u / (1 + |g|^2 / c) / w)
    return Pt, Pr, D, float(z["T0"]), x


def save(f, Pt, Pr, D, T0, x, **kw):
    np.savez(
        f,
        x=x,
        **kw,
        **{k: np.asarray(v) for k, v in Pt.items()},
        **({} if D is None else dict(D=D, T0=T0, **{"phi_" + k: np.asarray(v) for k, v in Pr.items()})),
    )


def form(D, T0, T=None):
    return [D[0] if T is None else T, 0.0, abs(D[1]), -D[3], 60.0, 1.0, T0, D[4]]  # the factor as a row for mover.h


def dressing(E, g2):
    """a factor for a plain state from its own samples of the local energy and |grad log psi|^2, nothing fitted.

    T = d N / (16 t), t = kinetic energy per electron: the inverse energy of four quanta of the mean zero-point motion (4 t / d each).
    After a joint refit T comes out near twice that, d N / (8 t)."""
    T = 2 * N / (16 * K * g2.mean())
    md = np.median(E)
    g = np.median(g2)
    return np.array([T, -(3**0.5) * 4 * 1.4826 * np.median(np.abs(E - md)), md, 2 * g, 2.8 * g]), 0.8 * T


# ---------------------------------------------------------------- the factor in JAX (parameter derivatives); its settings as smooth parameters
def settings(D, T0):
    return np.array([T0 * 1e3, D[2] / 100, np.log(abs(D[1])), np.log(D[3]), np.log(D[4])])


def unset(v):
    T0, m, w, c, c2 = v[0] * 1e-3, v[1] * 100, *map(np.exp if isinstance(v, np.ndarray) else jnp.exp, v[2:])
    return T0, -w, m, c, c2


def A(Pt, Pr, v, y):
    T0, w, m, c, c2 = unset(v)
    o = cheap.forces(C, Pt, Pr, y, False, False)
    q = cheap.forces(C, Pt, Pr, y + K * T0 * o["grad"] / (1 + o["g2"] / c2), False, True)
    u = q["E"] - m
    return u / (1 + q["g2"] / c + (u / w) ** 2)


# ---------------------------------------------------------------- sampling
def sample(Pt, Pr, D, T0, x, seed, burn, draws, thin=3, sub=None):
    """positions from psi'^2, columns of the front as in State.ev, acceptances"""
    s = smooth.engine(Pt, RS)
    sub = sub or SUB
    if D is None:
        xs, o, a = s.vmc(x, seed, 24 * burn, draws, thin * sub, STEP)
        return xs, o, [a.mean()]
    xs, a = fn.mover_sample(
        s, cheap.pack(C, Pt, Pr), D[2], [form(D, T0)], [0.0], x, seed, burn, draws, thin, sub, 1, STEP
    )
    return xs, s.ev(xs)[0].reshape(*xs.shape[:2], -1), a.mean(0)


def energy(Pt, Pr, D, T0, xs):
    """log|psi'|, exact local energy of psi'"""
    s = smooth.engine(Pt, RS)
    if D is None:
        o = s.ev(xs)[0].reshape(*xs.shape[:-1], -1)
        return o[..., 0], o[..., 4]
    o = fn.mover_energy(s, cheap.pack(C, Pt, Pr), D[2], [form(D, T0)], xs)
    return o[..., 3], o[..., 5]


def main(start, out, rounds, draws, mode):
    ch = int(env("CHAINS", 256))
    alone = mode == "alone"
    Pt, Pr, D, T0, x = load(start)
    if x is None:
        x = fn.start(ch, 77)
    x = x[np.random.default_rng(5).choice(len(x), ch, replace=len(x) < ch)]
    if alone:
        Pr = D = None
        T0 = 0.0
    elif D is None:
        xs, o, _ = sample(Pt, None, None, 0, x, 1, 40, 8)
        D, T0 = dressing(o[..., 4], o[..., 3])
    th, un = ravel_pytree({k: jnp.asarray(v) for k, v in Pt.items()})
    n = len(th)
    npy = lambda P: {k: np.asarray(v) for k, v in P.items()}
    q = np.asarray(th)
    if not alone:
        ph, uf = ravel_pytree({k: jnp.asarray(v) for k, v in Pr.items()})
        q = np.concatenate([q, [D[0]], np.asarray(ph), settings(D, T0)])

    def split(q):
        """parameters q = (theta, T, phi, settings) as the state's pieces"""
        if alone:
            return npy(un(jnp.asarray(q))), None, None, 0.0
        T0, w, m, c, c2 = unset(q[-NS:])
        return npy(un(jnp.asarray(q[:n]))), npy(uf(jnp.asarray(q[n + 1 : -NS]))), np.array([q[n], w, m, c, c2]), T0

    m = len(q)
    hold = (
        np.asarray(
            ravel_pytree(
                {k: np.full(np.shape(v), float(k in os.environ.get("FIX", "").split(","))) for k, v in Pt.items()}
            )[0]
        )
        > 0
    )
    hold = np.r_[hold, np.zeros(m - n, bool)]
    if not alone:
        hold[-NS + {"0": 0, "1": NS}.get(os.environ.get("HYPER"), 2) :] = os.environ.get("HYPER") != "1"
    hold = np.flatnonzero(hold)
    front = pmap(jax.grad(lambda t, y: js.value(C, un(t), y)))
    factor = pmap(jax.value_and_grad(lambda p, y: A(un(p[:n]), uf(p[n:-NS]), p[-NS:], y)))

    def slopes(q, Y):
        """derivatives of log psi' with respect to q; the factor's arguments are p = (theta, phi, settings)"""
        O = front(jnp.asarray(q[:n]), Y)
        if alone:
            return O
        a, B = factor(jnp.asarray(np.r_[q[:n], q[n + 1 :]]), Y)
        return np.c_[O - q[n] * B[:, :n], -a, -q[n] * B[:, n:]]

    G = S = nz = 0
    hist = []
    t0 = time.time()
    rng = np.random.default_rng(int(time.time()))
    eps = 1e-3
    for it in range(rounds):
        P = split(q)
        xs, o, acc = sample(*P, x, int(time.time()) % 10**7, 6, draws)
        x = xs[:, -1]
        ts = time.time() - t0
        e = energy(*P, xs)[1].reshape(-1)
        te = time.time() - t0
        Y = xs.reshape(-1, N, 2)
        every = 1 if it < 3 else 4
        j = np.arange(it % every, len(Y), every)
        z = rng.normal(size=(len(j), N, 2))  # the curvature needs many samples early, few later
        O = slopes(q, Y)
        R = (slopes(q, Y[j] + eps * z) - slopes(q, Y[j] - eps * z)) / (2 * eps)  # O and z . grad O
        md = np.median(e)
        cut = 8 * np.median(np.abs(e - md))
        ec = np.clip(e, md - cut, md + cut)
        lo, hi = np.quantile(O, [0.0005, 0.9995], axis=0)
        O = np.clip(O, lo, hi)
        O = O - O.mean(0)
        f = 2 * O.T @ (ec - ec.mean()) / len(e)
        cl = 8 * np.sqrt((R**2).mean(0))
        R = np.clip(R, -cl, cl)
        w = len(R) / (nz + len(R))
        nz += len(R)
        G = (1 - w) * G + w * K * R.T @ R / len(R)
        w = 1 / (it + 1)
        S = (1 - w) * S + w * O.T @ O / len(e)
        if len(hold):
            G[hold], G[:, hold], S[hold], S[:, hold], f[hold] = 0, 0, 0, 0, 0
            G[hold, hold] = S[hold, hold] = 1
        hist.append((q.copy(), f, e.mean(), e.std(), ec.std()))
        # modes of the curvature: U'GU = 1, U'SU = 1/omega.  Step along a mode only as far as it stands out of the noise sigma^2 / (n omega) of its estimate.
        d = np.sqrt(np.diag(G)) + 1e-12
        M = (G + MU * S) / d[:, None] / d + 2 * m / nz * np.eye(m)
        l, V = np.linalg.eigh(M)
        U = V / np.sqrt(l) / d[:, None]
        k = max(0, min(it, int(0.4 * (it + 1))))
        late = hist[k:]
        back = (M * d[:, None]) * d
        a = np.mean([U.T @ (back @ (h[0] - q)) - 0.5 * U.T @ h[1] for h in late], 0)
        noise = np.mean([h[4] ** 2 for h in late]) * np.einsum("ik,ij,jk->k", U, S, U) / (EFF * len(e) * len(late))
        keep = np.clip(1 - 1.5 * noise / np.maximum(a * a, 1e-30), 0, 1)
        dq = U @ (keep * a)
        size = np.sqrt(dq @ S @ dq)
        lim = min(1, 0.25 / size, np.sqrt(K / max(dq @ G @ dq, 1e-9))) if size > 0 else 0
        gain = -(keep * (2 - keep) * a * a).sum() + 0.0
        lim = min(
            lim, 1 / max(np.max(np.abs(dq) / (1 + np.abs(q))), 1e-9)
        )  # no parameter may more than double in a round
        c = e.reshape(ch, -1).mean(1)
        E = np.array([h[2] for h in late])
        D, T0 = P[2], P[3]
        fx = fn.mean_se(K * (-o[..., 2] - 2 * o[..., 3])) if alone else None
        print(
            f"round {it:2d} E {e.mean():9.1f} +- {c.std() / np.sqrt(ch):.1f} sd {e.std():.0f}  mean from round {k} {E.mean():9.1f} +- {c.std() / np.sqrt(ch * len(E)):.1f}  move {size:.3f} modes {(keep > 0).sum()}/{m} model gain {gain:.1f}"
            + (
                " flux %.0f +- %.0f" % fx
                if alone
                else f" T {1e3 * D[0]:.2f} T0 {1e3 * T0:.2f} w {-D[1]:.0f} c {D[3]:.0f} {D[4]:.0f}"
            )
            + " acc "
            + " ".join("%.2f" % v for v in acc)
            + f" [{ts:.0f}/{te:.0f}/{time.time() - t0:.0f}s]",
            flush=True,
        )
        q = q + lim * dq
        save(out, *split(q), x, hist=np.array([h[2:4] for h in hist]))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
