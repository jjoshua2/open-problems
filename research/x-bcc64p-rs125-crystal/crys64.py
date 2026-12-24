"""Polarized bcc 64-electron SJB crystal: log psi and local energy (verifier Ewald + kinetic), JAX float64.
Ansatz = PR #159/#250 SJB crystal (periodic image-summed Gaussians on 64 bcc sites, pair polynomial Jastrow with
parallel cusp, k-space pair Jastrow, crystal-field Fourier term, backflow), positions in bohr.
Params flattened as [log_alpha, u_par(8), eta_par(8), p_par(6), w_cf(4)] (27 numbers); unlike-spin channels kept inert."""
import os, sys, itertools
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as cn

N = 64; NC = 3 * N
KEYS = ["log_alpha", "u_par", "eta_par", "p_par", "w_cf"]
SIZES = [1, 8, 8, 6, 4]

def flatten(P):
    return np.concatenate([np.asarray(P[k], float).reshape(-1) for k in KEYS])
def unflatten(th):
    th = jnp.asarray(th); out = {}; i = 0
    for k, s in zip(KEYS, SIZES):
        out[k] = th[i] if s == 1 else th[i:i + s]; i += s
    return out

_UNIT = np.array([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]], float)
_SHIFTS = np.array(list(itertools.product((-1, 0, 1), repeat=3)), float)

def shells(B, nsh, scale=1.0):
    m = np.array(list(itertools.product(range(-4, 5), repeat=3)), float)
    G = (m @ B) * scale; g2 = np.round((G ** 2).sum(1), 10)
    pos = np.array([tuple(v) > (0, 0, 0) for v in m])
    Gp, g2p = G[pos], g2[pos]; o = np.argsort(g2p); Gp, g2p = Gp[o], g2p[o]
    out = []; i = 0
    while i < len(g2p) and len(out) < nsh:
        g0 = g2p[i]; j = i + 1
        while j < len(g2p) and abs(g2p[j] - g0) <= 1e-6 * max(1.0, g0): j += 1
        out.append(Gp[i:j]); i = j
    return out

class Cell:
    def __init__(s, rs):
        s.rs = float(rs); s.N = N
        cell = cn.make_cell(3, "bcc", N, 0, rs)
        s.A = np.array(cell.A); s.Ainv = np.linalg.inv(s.A); s.B = 2 * np.pi * s.Ainv.T
        s.cell = cell
        sc = (N * 4 * np.pi / 3 * rs ** 3 / abs(np.linalg.det(_UNIT))) ** (1 / 3)
        s.scale = sc
        r_in = 0.5 * sc * np.sqrt(3.0) / 2.0
        s.Lc = 0.99 * r_in
        s.sites = np.array([(i * s.A[0] + j * s.A[1] + k * s.A[2]) / 4.0 for i in range(4) for j in range(4) for k in range(4)])
        s.shifts = jnp.asarray(_SHIFTS @ s.A)
        s.Gs = shells(s.B, 6); s.Ks = shells(s.B, 4, 4.0)
        s.ew = cn.Ewald.build(cell.A); s.vfun = s.ew.energy_fn(N)
        s.iu = np.triu_indices(N, 1)

def minimg(C, d):
    f = d @ C.Ainv; d0 = d - jnp.round(f) @ C.A
    cand = jax.lax.stop_gradient(d0)[..., None, :] + C.shifts
    idx = jnp.argmin((cand ** 2).sum(-1), -1)
    return d0 + C.shifts[idx]

def poly_cut(t, c):
    pw = t[..., None] ** jnp.arange(c.shape[-1])
    return jnp.where(t < 1.0, (t - 1.0) ** 3 * (c * pw).sum(-1), 0.0)

def ucoef(free, gamma, Lc):
    return jnp.concatenate([free[:1], (3.0 * free[0] - gamma * Lc)[None], free[1:]])

def logpsi_one(C, P, x):
    r = x.reshape(N, 3)
    draw = r[:, None] - r[None]
    d = minimg(C, draw)
    dist = jnp.sqrt(jnp.where(np.eye(N, dtype=bool), 1.0, (d ** 2).sum(-1)))
    t = dist / C.Lc
    J = poly_cut(t, ucoef(P["u_par"], 0.25, C.Lc))[C.iu].sum()
    dp = draw[C.iu]
    for s, g in enumerate(C.Gs):
        J = J + P["p_par"][s] * jnp.cos(dp @ g.T).sum()
    for s, k in enumerate(C.Ks):
        J = J + P["w_cf"][s] * jnp.cos(r @ k.T).sum()
    eta = jnp.where(np.eye(N, dtype=bool), 0.0, poly_cut(t, P["eta_par"]))
    y = r + (eta[..., None] * d).sum(1)
    dd = minimg(C, y[:, None] - C.sites[None])
    disp = dd[:, :, None, :] + C.shifts[None, None]
    M = jnp.exp(-jnp.exp(P["log_alpha"]) * (disp ** 2).sum(-1)).sum(-1)
    sg, ld = jnp.linalg.slogdet(M)
    return J + ld, sg

def logpsi_batch(C, P, X):
    return jax.vmap(lambda z: logpsi_one(C, P, z)[0])(X)

def make_local(C):
    """local(P, z flat bohr) -> E_loc in Ha (total). Kinetic by reverse-over-reverse."""
    f = lambda P, z: logpsi_one(C, P, z)[0]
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
