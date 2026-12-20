# SPDX-License-Identifier: Apache-2.0
"""114 balanced electrons (57+57), simple-cubic cell, rs=20:
Slater-Jastrow-backflow.

Base ansatz is the 36-parameter patunz SJB form (u_par, u_anti, eta_par,
eta_anti: 8 polynomial terms each with 3D Kato cusps u'(0)=1/4 parallel,
1/2 antiparallel; p: 4 G-shell plane-wave Jastrow), parameters optimized
at this cell (initialized from the optimized sc66B rs=20 state,
polynomials refit at sc114 geometry, then SR + ESS-guarded
linear-method rounds). 
Contract: build(instance) -> apply_fn(params, x), x float64 (batch, 342)
bohr, N_up electrons first; returns (sign, log|psi|), each (batch,).
Requires JAX x64.
"""
import math

import numpy as np
import jax
import jax.numpy as jnp

N_U = 8      # polynomial terms in u (per spin channel)
N_ETA = 8    # polynomial terms in eta (per spin channel)
N_P = 4      # shells of G in the plane-wave Jastrow
LS = (1, 2, 3, 4)
W_FRAC = (0.55, 0.75, 0.95)
R0_FRAC = 0.30


def geometry(instance):
    if instance["model"] != "HEG3D" or instance["lattice"] != "sc":
        raise ValueError("this state is written for HEG3D on the sc cell")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    if (n_up, n_dn, rs) != (57, 57, 20.0):
        raise ValueError("this checkpoint is fitted for sc 57+57 at rs=20 only")
    L = ((n_up + n_dn) * 4.0 * np.pi / 3.0) ** (1.0 / 3.0) * rs
    return n_up, n_dn, L


def _closed_shell_half(ns, L):
    """Half-set of +-k pairs (plus k=0) filling ns closed-shell orbitals."""
    m = np.array([(a, b, c) for a in range(-4, 5) for b in range(-4, 5)
                  for c in range(-4, 5)])
    e = np.sum(m ** 2, 1)
    order = np.lexsort((m[:, 2], m[:, 1], m[:, 0], e))
    m, e = m[order], e[order]
    if ns and ns < len(e) and e[ns] == e[ns - 1]:
        raise ValueError(f"{ns} electrons do not fill a closed shell")
    occ = m[:ns]
    half = [v for v in occ if tuple(v) > (0, 0, 0)]
    assert 1 + 2 * len(half) == ns
    return np.array(half, dtype=float) * (2.0 * np.pi / L)


def _g_shells(L, n_shells=N_P):
    m = np.array([(a, b, c) for a in range(-4, 5) for b in range(-4, 5)
                  for c in range(-4, 5)])
    e = np.sum(m ** 2, 1)
    shells = sorted(set(e[e > 0].tolist()))[:n_shells]
    return [m[e == s] * (2.0 * np.pi / L) for s in shells]


def build(instance):
    n_up, n_dn, L = geometry(instance)
    n = n_up + n_dn
    lc = L / 2.0
    kh = jnp.asarray(_closed_shell_half(n_up, L))       # (28, 3), same for dn
    gsh = [jnp.asarray(g) for g in _g_shells(L)]
    spin = np.array([0] * n_up + [1] * n_dn)
    same = jnp.asarray(spin[:, None] == spin[None, :])
    off = jnp.asarray(~np.eye(n, dtype=bool))
    iu = np.triu_indices(n, 1)

    def poly_eval(r, coeffs):
        val = jnp.zeros_like(r) + coeffs[-1]
        for l in range(coeffs.shape[-1] - 2, -1, -1):
            val = val * r + coeffs[l]
        return jnp.where(r < lc, (r - lc) ** 3 * val, 0.0)

    def u_full(free, gamma):
        a1 = (3.0 * lc ** 2 * free[0] - gamma) / lc ** 3
        return jnp.concatenate([free[:1], a1[None], free[1:]])

    def single(params, x):
        r = x.reshape(n, 3)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d * d, -1)
        dist = jnp.sqrt(jnp.where(off, r2, 1.0))
        u = jnp.where(same,
                      poly_eval(dist, u_full(params["u_par"], 0.25)),
                      poly_eval(dist, u_full(params["u_anti"], 0.5)))
        logabs = jnp.sum(u[iu])
        dp = d[iu]
        for s, g in enumerate(gsh):
            logabs = logabs + params["p"][s] * jnp.sum(jnp.cos(dp @ g.T))
        eta = jnp.where(same,
                        poly_eval(dist, params["eta_par"]),
                        poly_eval(dist, params["eta_anti"]))
        eta = jnp.where(off, eta, 0.0)
        y = r + jnp.sum(eta[..., None] * d, axis=1)
        sign = 1.0
        for ys in (y[:n_up], y[n_up:]):
            ph = ys @ kh.T
            m = jnp.concatenate([jnp.ones((ys.shape[0], 1)),
                                 jnp.cos(ph), jnp.sin(ph)], axis=1)
            s, la = jnp.linalg.slogdet(m)
            sign, logabs = sign * s, logabs + la
        return sign, logabs

    def apply_fn(params, x):
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn
