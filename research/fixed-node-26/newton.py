"""Refit of psi' = psi_theta exp(-T A[phi]) by Newton steps with the kinetic curvature.

    python newton.py start.npz out.npz rounds draws alone|joint        env NE, RS, CHAINS, STEP, FIX, HYPER, SUB, MU

A = u / (1 + (u / w)^2), u = E_phi(x_mid) - m, x_mid = x + K T0 grad log phi (mover.h).  What diverges at the zeros fades there by the factor
1 / (1 + q / c), where q = (sum_i |grad_i log|D||^4)^(1/2) is large next to a zero only: grad log|D| in the drift goes to zero and
-K (lap D + 2 grad U . grad D) / D in E_phi to a constant h.
alone: psi_theta without the factor.  joint: theta, T, the positive part of phi and the factor's T0, m and h.  The parameters that set the zeros (h, flow, orb) are shared by theta and
phi, because the factor is steep at the zeros of phi.  The cap w and the fade c are held (HYPER=1 frees them, HYPER=0 holds T0 and m too): the energy hardly depends on them,
but steep values give rare huge local energies.  FIX: names of parameters of the front to hold.

For log psi -> log psi + d.O the energy is E + d.f + d.G.d + ..., f = 2 cov(E_L, O), so each round of samples at q_i estimates the optimum as q_i - G^-1 f_i / 2.
The next point is the mean of the estimates of the later rounds: all samples count, and no mode is slow.  E_L is the exact local energy of psi': its spread is half that
of E_theta + K |grad chi|^2, so a round is worth four.
The curvature is G = K <grad O grad O^T> for the parameters of the positive factor.  A parameter that moves the zeros has O ~ 1 / (distance to the zero), and there that form, which
comes from an integration by parts, is 4 to 100 times too large: it holds the zeros still.  For those G = <psi' O (H - E) psi' O> directly, K <grad(psi' O) grad(psi' O)^T / psi'^2>
+ <(V - E) O O^T>, with the smooth product psi' O differentiated along a random direction (`curvature`).
The samples come from psi'^2 (1 + |grad log|D||^2 / b) and carry weights: next to a zero E_L and the derivatives of the parameters that move it diverge, and averages over
psi'^2 alone are carried there by a few samples.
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
MU, SUB = env("MU", 0.37) * K, int(env("SUB", 24))  # damping, cheap moves per test of the factor
GUIDE = env("GUIDE", 26)  # how much more often the neighbourhood of the zeros is visited
LEAST = env("LEAST", 0.3)  # a refit stops after five rounds when two in a row expect to gain less than this
SAFE, FOLDS = (
    env("SAFE", 1.0),
    16,
)  # errors of the curvature added to it; groups of chains for the noise of the gradient
KEYS = tuple(js.init())
NODAL = ("h", "flow", "orb")
OWN = tuple(k for k in KEYS if k not in NODAL)  # OWN: parameters phi has for itself
SET = ("T0", "m", "w", "c", "h")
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
    """front, positive part of phi, D = [T, w, m, c, h], T0, positions (None where the file has none)"""
    z = np.load(f)
    x = z["x"] if "x" in z.files else None

    def get(k, prefix=""):
        """older files have four shells and no ripples"""
        full = np.zeros_like(js.init()[k])
        v = np.asarray(z[prefix + k], float) if prefix + k in z.files else full
        return np.append(v, np.zeros(8 - len(v))) if k in ("p", "ps") else v

    Pt = {k: get(k) for k in KEYS}
    if "D" not in z.files or not z["D"].size:
        return Pt, {k: Pt[k].copy() for k in OWN}, None, 0.0, x
    D = z["D"].copy()
    Pr = {k: get(k, "phi_") for k in OWN}
    if len(D) == 4:
        D = np.append(D, 0.0)  # files without the level h next to the zeros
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
    return [D[0] if T is None else T, D[1], T0, D[3], D[4]]  # the factor as a row for mover.h


def dressing(E, g2, near, n):
    """a factor for a plain state from its own samples of the local energy, |grad log psi|^2, q (nearness to a zero) and the part of the local energy that
    diverges at the zeros; nothing fitted.

    T = d N / (20 t), t = kinetic energy per electron: the inverse energy of five quanta of the mean zero-point motion (4 t / d each).
    h = typical value of n, about the kinetic energy of free electrons.  Any other value makes a narrow dent or ridge at every zero, T (h - n) deep.
    """
    T = 2 * N / (20 * K * g2.mean())
    md = np.median(E)
    w = 11 * 1.4826 * np.median(np.abs(E - md))
    return np.array([T, w, md, 15 * np.median(near), np.median(n)]), 0.7 * T


# ---------------------------------------------------------------- the factor in JAX (parameter derivatives); its settings as smooth parameters
def settings(D, T0):
    return np.array([T0 * 1e3, D[2] / 100, np.log(D[1]), np.log(D[3]), D[4] / 100])


def unset(v):
    w, c = map(np.exp if isinstance(v, np.ndarray) else jnp.exp, v[2:4])
    return v[0] * 1e-3, w, v[1] * 100, c, v[4] * 100


def A(Pt, Pr, v, y):
    T0, w, m, c, h = unset(v)
    o = cheap.forces(C, Pt, Pr, y, False, False)
    q = cheap.forces(C, Pt, Pr, y + K * T0 * (o["gu"] + o["gd"] / (1 + o["near"] / c)), False, True)
    u = q["E"] - (q["nodal"] - h) * q["near"] / (q["near"] + c) - m
    return u / (1 + (u / w) ** 2)


SLOPE = pmap(jax.grad(lambda p, y: A(*p, y), argnums=1))  # gradient of A with respect to the positions


# ---------------------------------------------------------------- sampling
def guide(D):
    """1 / b of the guided samples: b is a tenth of the median of |grad log|D||^2, so most samples are near a zero for some electron.  The error of the energy
    hardly depends on b, that of the forces on the zeros does: at 26 electrons, rs 10, 4570 with b = c / 1.7, 2910 with this one
    """
    return GUIDE / D[3]


def plain(c):
    """settings of the factor for a plain state whose samples are to be guided to the zeros"""
    return np.array([0.0, 1.0, 0.0, c, 0.0])


def sample(Pt, Pr, D, T0, x, seed, burn, draws, thin=3, sub=None, guided=False):
    """positions from psi'^2, or from psi'^2 (1 + guide |grad log|D||^2) if guided; columns of the front as in State.ev; acceptances"""
    s = smooth.engine(Pt, RS)
    sub = sub or SUB
    if D is None:
        xs, o, a = s.vmc(x, seed, 24 * burn, draws, thin * sub, STEP)
        return xs, o, [a.mean()]
    xs, a = fn.mover_sample(
        s,
        cheap.pack(C, Pt, Pr),
        D[2],
        [form(D, T0)],
        [0.0],
        x,
        seed,
        burn,
        draws,
        thin,
        sub,
        1,
        STEP,
        guided * guide(D),
    )
    return xs, s.ev(xs)[0].reshape(*xs.shape[:2], -1), a.mean(0)


def weights(Pt, Pr, D, T0, xs):
    """what guided samples count in averages over psi'^2"""
    if D is None:
        return np.ones(xs.shape[:-1])
    return 1 / (1 + guide(D) * fn.cheap_pass(smooth.engine(Pt, RS), cheap.pack(C, Pt, Pr), xs, False)[0][..., 2])


def energy(Pt, Pr, D, T0, xs, classes=8):
    """log|psi'|, local energy of psi'.  The Laplacian of the factor comes from second differences along 2 x classes probes, which adds noise of about 20 per
    sample but no bias; its gradient is exact.  classes = 0: exact, along all coordinates, several times the cost"""
    s = smooth.engine(Pt, RS)
    if D is None or not D[0]:
        o = s.ev(xs)[0].reshape(*xs.shape[:-1], -1)
        return o[..., 0], o[..., 4]
    par = cheap.pack(C, Pt, Pr)
    if not classes:
        o = fn.mover_energy(s, par, D[2], [form(D, T0)], xs)
        return o[..., 3], o[..., 5]
    o, g = fn.mover_probe(s, par, D[2], [form(D, T0)], xs, classes, int(time.time() * 1e3) % 10**9)
    f = -D[0] * SLOPE((Pt, Pr, settings(D, T0)), xs.reshape(-1, N, 2)).reshape(
        xs.shape
    )  # gradient of log|psi'| - log|psi_theta|
    return o[..., 0] + o[..., 3], o[..., 2] - K * (o[..., 4] + (f * (2 * g + f)).sum(-1))


def value(Pt, Pr, D, T0, x):
    """log|psi'|, sign and log|psi_theta|"""
    s = smooth.engine(Pt, RS)
    if not D[0]:
        return s.fval(x)[:, [0, 1, 0]].T
    return fn.mover_energy(s, cheap.pack(C, Pt, Pr), D[2], [form(D, T0)], x, 0)[:, [3, 4, 0]].T


def plain_statistics(Pt, xs):
    """what `dressing` needs from samples of a plain state"""
    s, x = smooth.engine(Pt, RS), xs.reshape(-1, 2 * N)
    o = s.ev(x)[0]
    q, g = fn.cheap_pass(s, cheap.pack(C, Pt, {k: Pt[k] for k in OWN}), x, False)
    zeros = cheap.pack(C, Pt, {k: 0 * Pt[k] for k in OWN})
    zeros[2] = 1e-9  # no contact term either: the gradient is that of log|D|
    d = fn.cheap_pass(s, zeros, x, False)[1]
    return o[:, 4], o[:, 3], q[:, 3], o[:, 4] - q[:, 0] - 2 * K * ((g - d) * d).sum(1)


# ---------------------------------------------------------------- one step
def curvature(O, O1, O2, l, sign, eps, W, V, moves, blocks=16):
    """second-order energy of log psi' -> log psi' + d.O, for blocks of samples: list of (samples, matrix).

    O, O1, O2 are the centred derivatives at y, y + eps z and y - eps z, l and sign the log and the sign of psi' there, V the potential energy minus the mean energy.
    """
    r1, r2 = (sign[i] * sign[0] * np.exp(l[i] - l[0]) for i in (1, 2))
    R = (O1 - O2) / (2 * eps)  # z . grad O
    Q = (r1[:, None] * O1 - r2[:, None] * O2) / (2 * eps)  # z . grad(psi' O) / psi'
    out = []
    for i in np.array_split(np.arange(len(O)), blocks):
        w = W[i][:, None]
        smooth_part = K * (R[i] * w).T @ R[i]
        zeros = K * (Q[i] * w).T @ Q[i] + (O[i] * w * V[i][:, None]).T @ O[i]
        out.append((len(i), np.where(moves[:, None] | moves, zeros, smooth_part) / len(i)))
    return out


def pair_prior(share=0.01):
    """curvature of the pair function (u, ur) as if every distance were visited with at least this share of the ideal gas's density.
    Without it a refit can change the function where no sample is, and the next state goes there"""
    r = (np.arange(400) + 0.5) / 400 * C.L / 2
    tau = jnp.asarray(r * r / 2)
    powers = lambda t: (2 * t / js.RW**2) ** jnp.arange(js.RN + 1)
    shapes = lambda t: jnp.concatenate([jnp.exp(-t / js.PW**2), js.LAGUERRE.T @ powers(t) * jnp.exp(-t / js.RW**2)])
    slope = np.asarray(jax.vmap(jax.jacfwd(shapes))(tau)) * r[:, None]  # derivatives with respect to r
    ideal = 2 * K * share * 2 * np.pi * r * (r[1] - r[0]) / (np.pi * N)
    P = (slope * ideal[:, None]).T @ slope
    n = len(js.PW)
    out = {k: np.zeros((np.size(v),) * 2) for k, v in js.init().items()}
    cross = np.zeros((2 * n, 2 * js.RN))
    for s, pairs in enumerate((C.same.sum() / 2, C.anti.sum() / 2)):
        out["u"][s::2, s::2] = pairs * P[:n, :n]
        out["ur"][s::2, s::2] = pairs * P[n:, n:]
        cross[s::2, s::2] = pairs * P[:n, n:]
    return out, cross


def with_error(G, floor, blocks):
    """curvature G + floor in units d of its diagonal, plus the size of its own error (a matrix, from the scatter of the blocks), so that no direction counts as
    soft for lack of samples"""
    M = G + floor
    d = np.sqrt(np.maximum(np.diag(M), np.diag(floor)))
    n = sum(c for c, _ in blocks)
    l, B = np.linalg.eigh(M / d[:, None] / d)
    r = np.sqrt(np.maximum(np.abs(l), 1e-8))
    T, back = B * r, B / r  # M = d T sign(l) T' d; T' back = 1
    error = 0
    for c, g in blocks:
        z = c / n * back.T @ ((g - G) / d[:, None] / d) @ back
        error = error + z @ z
    l2, B = np.linalg.eigh(error)
    l2, B = np.linalg.eigh(np.diag(np.sign(l)) + SAFE * (B * np.sqrt(np.maximum(l2, 0))) @ B.T)
    return T @ (B * np.maximum(l2, 0.5)) @ B.T @ T.T, d


def step(q, G, S, floor, blocks, rounds, least=0.0):
    """change of the parameters, its size, the damping (at least `least`), the number of modes that move and the gain to expect, tested on samples that did
    not choose the step.  rounds: (point, gradients from FOLDS separate groups of chains).

    The noise of the gradient, not the curvature, limits a refit where the local energy spreads widely.  Modes of the curvature move as far as they stand
    out of their noise, and the damping and the threshold are those with the best energy on the group of chains left out.
    """
    M, d = with_error(G, floor, blocks)
    M = M * d[:, None] * d
    f = np.mean([g + 2 * M @ (q - p) for p, g in rounds], 0)  # gradients at q
    best = None
    for damp in [least, *(max(least, 0.1 * K) * 2.0 ** np.arange(1, 24))]:
        l, B = np.linalg.eigh((M + damp * S) / d[:, None] / d)
        l = np.sqrt(np.maximum(l, 1e-9))
        U = B / l / d[:, None]  # modes, in which M + damp S = 1
        a = -0.5 * f @ U  # best amplitudes by group and mode
        curve = np.eye(len(l)) - damp * U.T @ S @ U
        rest = (a.sum(0) - a) / (FOLDS - 1)
        noise = np.array([np.delete(a, i, 0).var(0) for i in range(FOLDS)]) / (FOLDS - 2)
        for strict in (1.5, 4, 10):
            moves = np.clip(1 - strict * noise / np.maximum(rest**2, 1e-30), 0, 1) * rest
            gains = np.einsum("ik,kl,il->i", moves, curve, moves) - 2 * (moves * a).sum(1)
            mean = a.mean(0)
            keep = np.clip(1 - strict * a.var(0) / (FOLDS - 1) / np.maximum(mean**2, 1e-30), 0, 1)
            dq = U @ (keep * mean)
            size = np.sqrt(dq @ S @ dq)
            if size < 0.2 and dq @ G @ dq < K and (best is None or gains.mean() < best[-2]):
                best = dq, size, damp, (keep > 0).sum(), gains.mean(), gains.std() / np.sqrt(FOLDS)
    return best


def main(start, out, rounds, draws, mode):
    ch = int(env("CHAINS", 256))
    alone = mode == "alone"
    Pt, Pr, D, T0, x = load(start)
    if x is None:
        x = fn.start(ch, 77)
    x = x[np.random.default_rng(5).choice(len(x), ch, replace=len(x) < ch)]
    if alone or D is None:
        D, T0 = dressing(*plain_statistics(Pt, sample(Pt, None, None, 0, x, 1, 40, 8)[0]))
    c0 = D[3]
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
            P = npy(un(jnp.asarray(q)))
            return P, {k: P[k] for k in OWN}, plain(c0), 0.0
        T0, w, m, c, h = unset(q[-NS:])
        return npy(un(jnp.asarray(q[:n]))), npy(uf(jnp.asarray(q[n + 1 : -NS]))), np.array([q[n], w, m, c, h]), T0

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
        hold[-NS:] = dict(zip("01", ([True] * NS, [False] * NS))).get(os.environ.get("HYPER"), [k in "wc" for k in SET])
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

    at = {}  # where each parameter sits in q: front, then phi
    for prefix, first, names in (("", 0, KEYS), ("phi_", n + 1, OWN)):
        for k in sorted(names) if prefix == "" or not alone else ():
            at[prefix + k] = np.arange(first, first + np.size(Pt[k]))
            first += np.size(Pt[k])
    prior = np.zeros((m, m))
    own, cross = pair_prior()
    for prefix in ("",) if alone else ("", "phi_"):
        a, b = at[prefix + "u"], at[prefix + "ur"]
        prior[np.ix_(a, a)], prior[np.ix_(b, b)] = own["u"], own["ur"]
        prior[np.ix_(a, b)], prior[np.ix_(b, a)] = cross, cross.T
    prior[hold], prior[:, hold] = 0, 0
    moves = np.asarray(ravel_pytree({k: np.full(np.shape(v), float(k in NODAL)) for k, v in Pt.items()})[0]) > 0
    moves = np.r_[moves, np.zeros(m - n, bool)]  # parameters that move the zeros
    least = np.sqrt(np.where(moves, 6 * K, MU))  # modes with less curvature than this times <O^2> are damped
    S = 0
    hist, blocks, energies = [], [], []
    backs = small = 0
    t0 = time.time()
    rng = np.random.default_rng(int(time.time()))
    eps = 1e-3
    for it in range(rounds):
        P = split(q)
        xs, o, acc = sample(*P, x, int(time.time()) % 10**7, 6, draws, guided=True)
        x = xs[:, -1]
        ts = time.time() - t0
        e = energy(*P, xs)[1].reshape(-1)
        W = weights(*P, xs).reshape(-1)
        near = 1 / (1 + ((1 / W - 1) / (2.4 * GUIDE)) ** 2)  # one at ordinary positions, zero next to the zeros
        W /= W.mean()
        te = time.time() - t0
        Y = xs.reshape(-1, N, 2)
        mean, se = fn.weighted(e.reshape(ch, -1), W.reshape(ch, -1))
        if hist and mean > last[0] + 6 * np.hypot(se, last[1]) and backs < 6:
            print(f"round {it:2d} E {mean:9.1f} +- {se:.1f}: worse, halving the last step", flush=True)
            q, x, backs = (q + hist[-1][0]) / 2, before, backs + 1
            continue
        last, before, backs = (mean, se), x, 0
        O = slopes(q, Y)
        centre = W @ O / len(e)
        O = O - centre
        F = 2 * (W * (e - mean))[:, None] * O
        f = F.reshape(FOLDS, -1, m).mean(1)  # gradient of the energy, from groups of chains
        S = S + ((O * W[:, None]).T @ O / len(e) - S) / (len(hist) + 1)

        every = max(1, len(e) // (3072 if len(hist) < 3 else 1024))  # the curvature needs many samples early, few later
        j = np.arange(it % every, len(Y), every)
        z = rng.normal(size=(len(j), N, 2))
        around = [Y[j], Y[j] + eps * z, Y[j] - eps * z]
        l, sign, front_l = np.stack([value(*P, v.reshape(len(j), -1)) for v in around], 1)
        t = o.reshape(len(e), -1)[j]
        V = t[:, 4] + K * (t[:, 2] + t[:, 3]) - mean  # potential energy
        V -= (
            K * near[j] * (((front_l[1] - front_l[2]) / (2 * eps)) ** 2 - t[:, 3])
        )  # less noise from the direction, same mean
        blocks += curvature(O[j], *(slopes(q, v) - centre for v in around[1:]), l, sign, eps, W[j], V, moves)
        if len(hold):
            for M in (S, *(g for _, g in blocks[-16:])):
                M[hold], M[:, hold] = 0, 0
                M[hold, hold] = 1
            f[:, hold] = 0
        G = sum(c * g for c, g in blocks) / sum(c for c, _ in blocks)
        hist.append((q.copy(), f))
        energies.append((mean, np.sqrt((W * (e - mean) ** 2).mean())))
        k = int(0.4 * len(hist))
        damp = 0.0
        here = value(*P, xs.reshape(len(e), -1))[0]
        while True:
            # the samples must also stand for the next state: a rare position whose weight explodes is caught here
            dq, size, damp, moved, *gain = step(q, G, S, S * least[:, None] * least + prior, blocks, hist[k:], damp)
            change = value(*split(q + dq), xs.reshape(len(e), -1))[0] - here
            w = W * np.exp(2 * (change - np.median(change)))
            share = w.sum() ** 2 / (w**2).sum() * (W**2).sum() / W.sum() ** 2
            if share > 0.8 or damp > 1e4 * K:
                break
            damp = max(2 * damp, 0.1 * K)
        E = np.array(energies)[k:, 0]
        if alone:  # total flux, zero for a state without steps
            extra = "flux %.0f +- %.0f" % fn.weighted(K * (-o[..., 2] - 2 * o[..., 3]), W.reshape(ch, -1))
        else:
            extra = f"T {1e3 * P[2][0]:.2f} T0 {1e3 * P[3]:.2f} w {P[2][1]:.0f} c {P[2][3]:.0f} h {P[2][4]:.0f}"
        print(
            f"round {it:2d} E {mean:9.1f} +- {se:.1f} sd {energies[-1][1]:.0f} {1.4826 * np.median(np.abs(e - np.median(e))):.0f}"
            f"  mean from round {k} {E.mean():9.1f} +- {se / np.sqrt(len(E)):.1f}  move {size:.3f} damp {damp / K:.1f} share {share:.2f} modes {moved}/{m} expected gain {gain[0]:.1f} +- {gain[1]:.1f} {extra}"
            f" acc {' '.join('%.2f' % v for v in acc)} [{ts:.0f}/{te:.0f}/{time.time() - t0:.0f}s]",
            flush=True,
        )
        q = q + dq
        P = split(q)
        save(out, *((P[0], None, None, 0.0) if alone else P), x, hist=np.array(energies))
        small = small + 1 if gain[0] > -LEAST else 0
        if len(hist) >= 5 and small > 1:
            print("nothing left to gain", flush=True)
            break


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
