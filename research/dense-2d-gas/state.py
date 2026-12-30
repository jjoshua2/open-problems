# SPDX-License-Identifier: Apache-2.0
"""Dense 2D electron gas, square cell, closed shells: pair, shell, three-electron and backflow terms.

log|psi| = log|det A_up(q)| + log|det A_dn(q)|
         + sum_{i<j} u_s(r_ij)                          pair term, cut off at Lc = L/2, cusp slope 1/3 (same spin) or 1 (opposite)
         + sum_shells p (|rho_G|^2 - N) + p' (|m_G|^2 - N)   eight shells of charge and spin modes, half set of G
         + sum_{c<=d} t_cd sum_i U_i^c . U_i^d           three-electron term from bounded neighbour vectors
q_i = r_i + sum_j eta_s(r_ij) (r_i - r_j)               short-range backflow, cut off at Lc
          + rs sum_G b_s sum_j Ghat sin(G.(r_i - r_j))   eight shells of plane-wave backflow
          + rs sum_c b_c U_i^c                           backflow along the bounded vectors
U_i^c = V / sqrt(1 + |V|^2 / 4), V = sum_j (r_i - r_j)/rs exp(-w |r_i - r_j|^2 / L^2), six widths w, same and opposite spin.
All numbers come from the checkpoint. build(instance) -> f(params, x) -> (sign, log|psi|), x of shape (batch, 2N) in bohr.
"""
import numpy as np
import jax
import jax.numpy as jnp

SHELLS = 8
WIDTHS = np.array([.65, 1., 1.6, 2.5, 4., 6.5])


def _modes(limit=9):
    m = np.array([(a, b) for a in range(-limit, limit + 1) for b in range(-limit, limit + 1)])
    e = (m ** 2).sum(1)
    o = np.lexsort((m[:, 1], m[:, 0], e))
    return m[o], e[o]


def build(instance):
    p = instance["params"]
    if instance["model"] != "HEG2D" or instance["lattice"] != "square" or p.get("twist", "Gamma") != "Gamma":
        raise ValueError("written for HEG2D on the square cell at zero twist")
    nu, nd, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    if nu != nd:
        raise ValueError("written for equal spins")
    n = nu + nd
    L = rs * np.sqrt(np.pi * n)
    m, e = _modes()
    if e[nu] == e[nu - 1]:
        raise ValueError("open shell")
    half = lambda v: v[(v[:, 0] > 0) | ((v[:, 0] == 0) & (v[:, 1] > 0))]
    k = jnp.asarray(half(m[:nu]) * 2 * np.pi / L)
    low = np.unique(e)[1:SHELLS + 1]
    G = half(m[(e > 0) & (e <= low[-1])])
    shell = np.searchsorted(low, (G ** 2).sum(1))
    Gh = jnp.asarray(G / np.linalg.norm(G, axis=1)[:, None])
    G = jnp.asarray(G * 2 * np.pi / L)
    I, K = np.triu_indices(n, 1)
    opp = ((I < nu) != (K < nu)).astype(int)
    gamma = jnp.asarray(np.where(opp, 1., 1. / 3))
    other = np.array([[0] * nu + [1] * nd])
    same_ik = jnp.asarray((other.T == other).astype(float))
    sz = jnp.asarray(np.where(np.arange(n) < nu, 1., -1.))
    tc, td = np.triu_indices(12)

    def cut(x, C):                                  # (x - 1)^3 sum_l C_l x^l for x < 1
        v = C[:, -1]
        for l in range(C.shape[1] - 2, -1, -1):
            v = v * x + C[:, l]
        return jnp.where(x < 1, (x - 1) ** 3 * v, 0.)

    def one(q, x):
        r = x.reshape(n, 2)
        d = r[I] - r[K]
        d = d - L * jnp.round(d / L)
        Lc = L / 2
        z = jnp.sqrt((d ** 2).sum(-1)) / Lc
        a = q["u"][opp]                             # (pairs, 8): constant term, then powers 2 to 8
        C = jnp.concatenate([a[:, :1], 3 * a[:, :1] - gamma[:, None] * Lc, a[:, 1:]], 1)
        J = cut(z, C).sum()
        move = cut(z, q["eta"][opp])[:, None] * d
        y = r + jnp.zeros((n, 2)).at[I].add(move).at[K].add(-move)
        ph = r @ G.T
        co, si = jnp.cos(ph), jnp.sin(ph)
        J = J + q["charge"][shell] @ (co.sum(0) ** 2 + si.sum(0) ** 2 - n) + q["spin"][shell] @ ((sz @ co) ** 2 + (sz @ si) ** 2 - n)
        b = q["wave"][:, shell]                     # (same or opposite, modes)
        sc = jnp.stack([same_ik @ co, (1 - same_ik) @ co])
        ss = jnp.stack([same_ik @ si, (1 - same_ik) @ si])
        y = y + 2 * rs * ((si * (b[:, None] * sc).sum(0) - co * (b[:, None] * ss).sum(0)) @ Gh)
        f = d / L
        im = jnp.stack([f, f - 1., f + 1.], -1)                      # three images along each axis: the next is below 1e-15
        w = jnp.asarray(4 * np.pi ** 2 * (n / 26) * WIDTHS)
        g = jnp.exp(-w[:, None, None, None] * im[None] ** 2)
        v = L / rs * (g * im[None]).sum(-1) * g.sum(-1)[:, :, ::-1]  # (6, pairs, 2)
        v = jnp.stack([v * (1 - opp)[None, :, None], v * opp[None, :, None]], 1).reshape(12, -1, 2).swapaxes(0, 1)
        V = jnp.zeros((n, 12, 2)).at[I].add(v).at[K].add(-v)
        U = V / jnp.sqrt(1 + (V * V).sum(-1, keepdims=True) / 4)
        J = J + q["three"] @ jnp.einsum("nca,nda->cd", U, U)[tc, td]
        y = y + rs * jnp.einsum("c,nca->na", q["bound"], U)
        sign = 1.
        for s in (y[:nu], y[nu:]):
            t = s @ k.T
            sg, lg = jnp.linalg.slogdet(jnp.concatenate([jnp.ones((nu, 1)), jnp.cos(t), jnp.sin(t)], 1))
            sign, J = sign * sg, J + lg
        return sign, J

    def f(params, x):
        q = {a: jnp.asarray(b) for a, b in params.items()}
        return jax.vmap(lambda z: one(q, z))(x)
    return f
