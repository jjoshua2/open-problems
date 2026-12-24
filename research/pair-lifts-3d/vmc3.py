"""Sampling and averages for jstate3.py on 4 CPU cores.  Arrays are (chains, draws, ...)."""
import os
os.environ.setdefault("XLA_FLAGS", "--xla_force_host_platform_device_count=4 --xla_cpu_multi_thread_eigen=false")
import functools, numpy as np, jax, jax.numpy as jnp, jstate3 as js
from jax.sharding import NamedSharding, Mesh, PartitionSpec as PS
nd = len(jax.devices()); SH = NamedSharding(Mesh(np.array(jax.devices()), "d"), PS("d"))
def pmap(q, bs=8):
    """q(p, *row) over the first axis of the arrays, spread over the cores, in batches that fit the cache"""
    @jax.jit
    def F(p, a): return jax.vmap(lambda Z: jax.lax.map(lambda z: jax.vmap(lambda u: q(p, *u))(z), Z))(a)
    def run(p, *a):
        a = [np.asarray(z) for z in a]; n = len(a[0]); m = -(-n // (nd * bs)) * nd * bs; ix = np.arange(m) % n; g = F(p, tuple(jax.device_put(z[ix].reshape(nd, -1, bs, *z.shape[1:]), SH) for z in a)); return jax.tree.map(lambda z: np.asarray(z).reshape(m, *z.shape[3:])[:n], g)
    return run
def start(C, m, seed): return np.random.default_rng(seed).random((m, C.N, 3)) * C.L
class Sampler:
    """Langevin moves with psi^2 of the front state; with a factor (T > 0) every block of moves is accepted or rejected as one with exp(-2 T dA)"""
    def __init__(s, C, factor=None):
        s.C = C; K = 1.
        def move(P, st, key, tau):
            x, v, g = st; a, b = jax.random.split(key); lim = lambda g: g * 2 / (1 + jnp.sqrt(1 + 4 * tau * (g * g).sum(-1, keepdims=True)))
            m = x + tau * lim(g); y = m + jnp.sqrt(tau) * jax.random.normal(a, x.shape); o = js.local(C, P, y); r = 2 * (o["val"] - v) + (((y - m)**2).sum() - ((x - y - tau * lim(o["grad"]))**2).sum()) / (2 * tau)
            ok = jnp.log(jax.random.uniform(b)) < r; return tuple(jnp.where(ok, p, q) for p, q in zip((y, o["val"], o["grad"]), (x, v, g))), jnp.minimum(1., jnp.exp(r))
        def block(Q, x, A, key, tau, n):
            P, D = Q; o = js.local(C, P, x); key, k1 = jax.random.split(key); (y, _, _), a = jax.lax.scan(lambda st, k: move(P, st, k, tau), (x, o["val"], o["grad"]), jax.random.split(key, n))
            if factor is None: return y, A, a.mean(), 1.
            B = factor(D, y); ok = jnp.log(jax.random.uniform(k1)) < -2 * (B - A); return jnp.where(ok, y, x), jnp.where(ok, B, A), a.mean(), 1. * ok
        s.block = block; s.factor = factor; s.runs = {}
    def __call__(s, P, x, seed, burn, draws, thin, tau, D=None):
        """burn and draws in blocks of `thin` moves"""
        if (burn, draws, thin) not in s.runs:
            def chain(Q, x, key):
                P, D, tau = Q; A = 0. if s.factor is None else s.factor(D, x)
                def one(st, k): y, A, a, b = s.block((P, D), *st, k, tau, thin); return (y, A), (y, a, b)
                _, (xs, a, b) = jax.lax.scan(one, (x, A), jax.random.split(jax.random.wrap_key_data(key), burn + draws)); return xs[burn:], a.mean(), b.mean()
            s.runs[burn, draws, thin] = pmap(chain)
        ks = np.asarray(jax.random.key_data(jax.random.split(jax.random.key(seed), len(x)))); xs, a, b = s.runs[burn, draws, thin]((P, D, tau), x, ks); return xs, a.mean(), b.mean()
def jack(f, n): al = np.arange(n); j = np.array([f(np.delete(al, i)) for i in al]); return float(f(al)), float(np.sqrt((n - 1) / n * ((j - j.mean(0))**2).sum()))
def mean_se(e): c = e.mean(1); return float(c.mean()), float(c.std(ddof=1) / np.sqrt(len(c)))
def rhat(a): h = a.shape[1] // 2; b = np.concatenate([a[:, :h], a[:, h:2 * h]]); return float(np.sqrt((h - 1) / h + b.mean(1).var(ddof=1) / b.var(1, ddof=1).mean()))
def flat(P): from jax.flatten_util import ravel_pytree as r; return r({k: jnp.asarray(v, float) for k, v in P.items()})
def published(C, path):
    """least-squares start from a published checkpoint (patunz): Gaussians instead of polynomials that stop at half the box"""
    z = np.load(path); P = js.init(); L, rs = C.L * C.rs, C.rs; rc = L / 2; d = np.random.default_rng(1).random((20000, 3)) * C.L / 2; d[:6000] *= .4; r = np.sqrt((d**2).sum(1)) * rs; v = 1 - np.cos(C.k * d); t = (v * (1 + v / 6 + 2 * v * v / 45)).sum(1) / C.k**2; G = np.exp(-t[:, None] / js.PW**2); w = np.clip(1 - np.exp(-(r / rs / .5)**4), 3e-3, 1) if rs > 6 else np.ones(len(r))
    for s, nm, g in ((0, "par", .25), (1, "anti", .5)):
        a = z["u_" + nm]; a = np.concatenate([a[:1], [(3 * rc**2 * a[0] - g) / rc**3], a[1:]]); R = np.sqrt(2 * t); f = lambda c: np.where(r < rc, (r - rc)**3 * (r[:, None]**np.arange(len(c)) @ c), 0.)
        for k, y, A in (("u", f(a) - g * rs * R * np.exp(-R * R), np.c_[G, np.ones(len(d))]), ("h", f(z["eta_" + nm]), G)): q = np.linalg.lstsq(np.r_[A * w[:, None], 1e-4 * np.sqrt(len(d)) * np.eye(A.shape[1])], np.r_[y * w, np.zeros(A.shape[1])], rcond=None)[0]; P[k][:, s] = q[:7]
    P["p"] = z["p"].copy(); return P  # sum over all pairs and +-G equals |rho|^2 - N over half of the G
