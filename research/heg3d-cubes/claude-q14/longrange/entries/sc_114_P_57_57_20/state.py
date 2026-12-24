# SPDX-License-Identifier: Apache-2.0
"""Unpolarized 3D electron gas in a simple cubic cell at the Gamma point (closed shells):
Slater-Jastrow-backflow with a three-body force-squared factor.

  log|psi| = sum_{i<j} u_s(r_ij) + sum_shells [pc_m (|rho_G|^2 - N) + ps_m (|sigma_G|^2 - N)]
             + sum_i cap tanh(w_i / cap) + log|det_up(y)| + log|det_dn(y)|,   w_i = sum_cd T_cd V_ic . V_id
  y_i = r_i + sum_j eta_s(r_ij) d_ij + sum_G G sum_j (bc_m + bs_m z_i z_j) sin(G.r_ij),   V_ic = sum_j g_c(r_ij) d_ij

s is same or opposite spin. All radial functions are (x-1)^3 x^k with x = r/Lc, Lc = L/2, and vanish for x >= 1.
u has the contact slopes 1/4 (same spin) and 1/2 (opposite). rho_G = sum_j e^{iG.r_j}, sigma_G is the same with the
spin sign. The four g_c per spin relation are (x-1)^3 x^k, k = 0..3. The Slater-Jastrow-backflow form follows
patunz/qmbl-heg2d state3d.py (Apache-2.0); this is an independent implementation. Prepared by an AI system.

Contract: build(instance) -> apply_fn(params, x), x float64 (batch, 3N) in bohr, up electrons first;
returns (sign, log|psi|). Needs JAX x64.
"""
import numpy as np
import jax
import jax.numpy as jnp


def _half(mmax=6):
    r = range(-mmax, mmax + 1)
    m = np.array([(a, b, c) for a in r for b in r for c in r if (a, b, c) > (0, 0, 0)])
    e = (m ** 2).sum(1)
    o = np.lexsort((m[:, 2], m[:, 1], m[:, 0], e))
    return m[o], e[o]


def build(instance):
    if instance["model"] != "HEG3D" or instance["lattice"] != "sc":
        raise ValueError("written for HEG3D on the simple cubic cell")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma" or int(p["N_up"]) != int(p["N_dn"]):
        raise ValueError("unpolarized, Gamma twist only")
    m, rs = int(p["N_up"]), float(p["rs"])
    n = 2 * m
    L = (n * 4.0 * np.pi / 3.0) ** (1.0 / 3.0) * rs
    lc = L / 2.0
    q = 2.0 * np.pi / L
    vec, e = _half()
    nk = (m - 1) // 2
    if e[nk - 1] == e[nk]:
        raise ValueError("open shell")
    kh = jnp.asarray(vec[:nk] * q)
    levels = np.unique(e)
    same = np.kron(np.eye(2), np.ones((m, m))).astype(bool)
    pick = jnp.asarray(same.astype(float))
    spin = jnp.asarray(np.r_[np.ones(m), -np.ones(m)])
    far = jnp.asarray(np.eye(n) * 4.0 * L * L)

    def poly(x, c):                                     # (x-1)^3 sum_k c_k x^k
        v = jnp.zeros_like(x) + c[-1]
        for k in range(c.shape[0] - 2, -1, -1):
            v = v * x + c[k]
        return (x - 1.0) ** 3 * v

    def single(params, xi):
        ns = params["pc"].shape[0]
        keep = np.isin(e, levels[:ns])
        G = jnp.asarray(vec[keep] * q)
        shell = np.searchsorted(levels, e[keep])
        r = xi.reshape(n, 3)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        x = jnp.sqrt(jnp.sum(d * d, -1) + far) / lc
        inside = x < 1.0
        x = jnp.where(inside, x, 1.0)                   # (x-1)^3 = 0 there
        u = jnp.where(same, poly(x, params["u_same"]), poly(x, params["u_opp"]))
        la = 0.5 * jnp.sum(u)
        ph = r @ G.T
        c, s = jnp.cos(ph), jnp.sin(ph)
        rho = jnp.sum(c, 0) ** 2 + jnp.sum(s, 0) ** 2 - n
        sig = (spin @ c) ** 2 + (spin @ s) ** 2 - n
        la = la + jnp.sum(params["pc"][shell] * rho + params["ps"][shell] * sig)
        base = (x - 1.0) ** 3
        V = []
        for mask in (pick, 1.0 - pick):
            f = base * mask
            for k in range(4):
                V.append(jnp.sum(f[..., None] * d, axis=1))
                f = f * x
        V = jnp.stack(V)                                # (8, n, 3)
        w = jnp.einsum("cd,cia,dia->i", params["T"], V, V)
        la = la + params["cap"] * jnp.sum(jnp.tanh(w / params["cap"]))
        eta = jnp.where(same, poly(x, params["eta_same"]), poly(x, params["eta_opp"]))
        y = r + jnp.sum(eta[..., None] * d, axis=1)
        z = spin[:, None]                               # plane-wave backflow
        bc, bs = params["bc"][shell], params["bs"][shell]
        ca = bc * jnp.sum(c, 0) + z * bs * (spin @ c)
        sa = bc * jnp.sum(s, 0) + z * bs * (spin @ s)
        y = y + (s * ca - c * sa) @ G
        sign = 1.0
        for ys in (y[:m], y[m:]):
            a = ys @ kh.T
            A = jnp.concatenate([jnp.ones((m, 1)), jnp.cos(a), jnp.sin(a)], axis=1)
            sg, l = jnp.linalg.slogdet(A)
            sign, la = sign * sg, la + l
        return sign, la

    return lambda params, x: jax.vmap(lambda xi: single(params, xi))(x)
