"""Polarized bcc64 SJB crystal + per-electron capped three-body term (extends crys64).
Three-body (as in the bcc27 lane): displacements in rs units, smooth C2 cutoff at RC = 0.98*(half nearest lattice vector),
Zv_i = sum_j g_w(r_ij) fv . s_ij (vector, 3 comps), Zt_i = sum_j g_w(r_ij) ft . T(s_ij) (l=2 tensor, 5 comps),
w_i = 1/2 (|Zv_i|^2 + Zt_i^2), contribution sum_i 2 tanh(w_i/2); plus bounded scalar (f0 + S0.fs)/N capped the same way.
Params: crys64 27 + fv(4,3) + ft(4,5) + f0(1) + fs(4) = 64."""
import numpy as np, jax, jax.numpy as jnp
import crys64 as c
from crys64 import N, minimg, Cell

FW = np.array([0.48, 0.68, 0.95, 1.35])
KEYS3 = c.KEYS + ["fv", "ft", "f0", "fs"]

def flatten3(P):
    return np.concatenate([np.asarray(P[k], float).reshape(-1) for k in KEYS3])
def unflatten3(th):
    th = jnp.asarray(th); out = c.unflatten(th[:27]); i = 27
    out["fv"] = th[i:i + 12].reshape(4, 3); i += 12
    out["ft"] = th[i:i + 20].reshape(4, 5); i += 20
    out["f0"] = th[i]; i += 1
    out["fs"] = th[i:i + 4]
    return out
def init3(th27, scale=0.05, seed=0):
    rng = np.random.default_rng(seed)
    return np.concatenate([np.asarray(th27, float), scale * rng.normal(size=12), scale * rng.normal(size=20), np.zeros(5)])

def setup(C):
    C.RC = 0.98 * 0.5 * min(np.linalg.norm(C.A[i] + C.A[j]) for i in range(3) for j in range(i + 1, 3))
    return C

def cutoff(C, R):
    t = jnp.minimum(R / C.RC, 1.0) ** 2
    return jnp.where(R < C.RC, (1 - t) ** 3, 0.0)

def three_body(C, P, r, S0):
    s0 = minimg(C, r[:, None] - r[None]) / C.rs
    tau = (s0 ** 2).sum(-1)
    R = jnp.sqrt(tau + 1e-300)
    off = (1.0 - np.eye(N)) * cutoff(C, R)
    r3 = np.sqrt(3.0)
    T = jnp.stack([r3 * s0[..., 0] * s0[..., 1], r3 * s0[..., 1] * s0[..., 2], r3 * s0[..., 0] * s0[..., 2],
                   0.5 * r3 * (s0[..., 0] ** 2 - s0[..., 1] ** 2), s0[..., 2] ** 2 - 0.5 * (s0[..., 0] ** 2 + s0[..., 1] ** 2)], -1)
    g = jnp.exp(-tau[..., None] / FW ** 2) * off[..., None]
    Zv = jnp.einsum("ijw,wd,ijd->id", g, P["fv"], s0)
    Zt = jnp.einsum("ijw,wc,ijc->ic", g, P["ft"], T)
    w_i = 0.5 * ((Zv ** 2).sum(-1) + (Zt ** 2).sum(-1))
    scal = (P["f0"] + S0 @ P["fs"]) / N
    return (2.0 * jnp.tanh(w_i / 2.0)).sum() + N * 2.0 * jnp.tanh(scal / 2.0)

def logpsi_one3(C, P, x):
    lp, sg = c.logpsi_one(C, P, x)
    r = x.reshape(N, 3)
    S0 = []
    for g in C.Gs[:4]:
        p = r @ jnp.asarray(g).T
        S0.append((jnp.cos(p).sum(0) ** 2 + jnp.sin(p).sum(0) ** 2 - N).sum())
    return lp + three_body(C, P, r, jnp.stack(S0)), sg

def make_local3(C):
    f = lambda P, z: logpsi_one3(C, P, z)[0]
    vpot = C.vfun
    def one(P, z):
        def grads(q):
            return jax.grad(f, 1)(P, q)
        gr, pull = jax.vjp(grads, z)
        n = z.shape[0]
        def body(j, acc):
            e = jnp.zeros(n).at[j].set(1.0)
            return acc + pull(e)[0][j]
        lr = jax.lax.fori_loop(0, n, body, 0.0)
        T = -0.5 * (lr + (gr * gr).sum())
        return T + vpot(z), f(P, z)
    return one
