# SPDX-License-Identifier: Apache-2.0
"""Slater-Jastrow-backflow + capped explicit three-body Jastrow, HEG2D square.

psi(R) = exp(J2 + Jpw + J3) * det[phi_k(y_i)]_up * det[phi_k(y_i)]_dn
  y_i = r_i + sum_{j!=i} eta_{s_i s_j}(r_ij) d_ij      (minimum image)
  J2  = sum_{i<j} u_{s_i s_j}(r_ij),
        u(r) = (r-Lc)^3 * P(r) for r < Lc = L/2, else 0; one coefficient of
        P is fixed by the Kato cusp du/dr(0) = 1/3 (parallel) or 1
        (antiparallel). eta has the same (r-Lc)^3 polynomial form.
  Jpw = sum_{i<j} sum_s p_s sum_{G in shell s} cos(G.d_ij),
        shells |m|^2 = 1, 2, 4, 5.
  J3  = sum_i tcap * tanh(w_i / tcap),
        w_i = -(1/N) sum_{w,m} c3[w,m] (|Z_i^{w,m}|^2 - sum_j |t_ij^{w,m}|^2),
        t_ij = exp(-r_ij^2/(2 w^2)) (1-r_ij^2/Lc^2)^3 ((dx_ij+i dy_ij)/w)^m
               for r_ij < Lc, else 0; m in {1,2,3,4,6}, w in {1.2,2,3} rs.
        The per-electron cap tcap bounds the quadratic three-electron
        exponent (crowded configurations cannot hide weight); tcap -> inf
        recovers the uncapped term. No erf/asinh anywhere.
Base architecture and starting checkpoint (u_par, eta_par, p for
HEG2D/square_21_P_21_0_5, the listed state) are patunz's
(github.com/patunz/qmbl-heg2d, Apache-2.0). The capped three-electron term
(c3, tcap=0.5) was added and all 35 parameters refitted at this cell by
Muse (Muse Spark 1.3, Muse) with stochastic reconfiguration.
build(instance) -> apply_fn(params, x): x float64 (batch, 2N) bohr,
spin-up first, returns (sign, log|psi|). Requires JAX with x64 enabled.
"""
import numpy as np
import jax
import jax.numpy as jnp

MS = (1, 2, 3, 4, 6)
WS = (1.2, 2.0, 3.0)        # three-body widths, units of rs
P_SHELLS = (1, 2, 4, 5)     # |m|^2 of plane-wave Jastrow shells


def _half_shell(ns, L):
    m = np.array([(a, b) for a in range(-9, 10) for b in range(-9, 10)])
    e = (m ** 2).sum(1)
    m = m[np.lexsort((m[:, 1], m[:, 0], e))]
    es = np.sort(e)
    if ns and es[ns] == es[ns - 1]:
        raise ValueError("not a closed shell")
    occ = m[:ns]
    half = [v for v in occ if v[0] > 0 or (v[0] == 0 and v[1] > 0)]
    return np.array(half, float).reshape(-1, 2) * (2 * np.pi / L)


def build(instance):
    if instance["model"] != "HEG2D" or instance["lattice"] != "square":
        raise ValueError("HEG2D square cell only")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    n = n_up + n_dn
    L = np.sqrt(n * np.pi) * rs
    Lc = L / 2.0
    k_up = jnp.asarray(_half_shell(n_up, L))
    k_dn = jnp.asarray(_half_shell(n_dn, L))
    mgrid = np.array([(a, b) for a in range(-3, 4) for b in range(-3, 4)])
    egrid = (mgrid ** 2).sum(1)
    shells = [jnp.asarray(mgrid[egrid == s] * (2 * np.pi / L)) for s in P_SHELLS]
    spin = np.array([0] * n_up + [1] * n_dn)
    same = jnp.asarray(spin[:, None] == spin[None, :])
    off = jnp.asarray(~np.eye(n, dtype=bool))
    iu = np.triu_indices(n, 1)

    def poly_cut(r, c):
        # (r-Lc)^3 * sum_l c_l r^l for r<Lc else 0; c may be (deg+1,) 
        val = c[-1] + 0.0 * r
        for k in range(c.shape[0] - 2, -1, -1):
            val = val * r + c[k]
        return jnp.where(r < Lc, (r - Lc) ** 3 * val, 0.0)

    def u_coeffs(free, gamma):
        a1 = (3 * Lc ** 2 * free[0] - gamma) / Lc ** 3
        return jnp.concatenate([free[:1], a1[None], free[1:]])

    def single(params, x):
        r = x.reshape(n, 2)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d ** 2, -1)
        dist = jnp.sqrt(jnp.where(off, r2, 1.0))
        u = jnp.where(same, poly_cut(dist, u_coeffs(params["u_par"], 1.0 / 3.0)),
                      poly_cut(dist, u_coeffs(params["u_anti"], 1.0)))
        J = jnp.sum(u[iu])
        dp = d[iu]
        for s, g in enumerate(shells):
            J = J + params["p"][s] * jnp.sum(jnp.cos(dp @ g.T))
        eta = jnp.where(same, poly_cut(dist, params["eta_par"]),
                        poly_cut(dist, params["eta_anti"]))
        eta = jnp.where(off, eta, 0.0)
        y = r + jnp.sum(eta[..., None] * d, axis=1)
        cut = jnp.where(off & (r2 < Lc ** 2), (1 - r2 / Lc ** 2) ** 3, 0.0)
        z = d[..., 0] + 1j * d[..., 1]
        c3 = jnp.asarray(params["c3"]).reshape(len(WS), len(MS))
        w_i = jnp.zeros(n)
        for wi, wrs in enumerate(WS):
            w = wrs * rs
            g = jnp.exp(-r2 / (2 * w * w)) * cut
            zw = z / w
            pw = jnp.ones_like(zw)
            powers = {}
            for m in range(1, max(MS) + 1):
                pw = pw * zw
                powers[m] = pw
            for mi, m in enumerate(MS):
                t = g * powers[m]
                Zi = jnp.sum(t, 1)
                w_i = w_i - c3[wi, mi] * (jnp.abs(Zi) ** 2
                                          - jnp.sum(jnp.abs(t) ** 2, 1)) / n
        tcap = jnp.asarray(params["tcap"], dtype=jnp.float64)
        J = J + jnp.sum(tcap * jnp.tanh(w_i / tcap))
        sign, logabs = 1.0, J
        for ys, ks in ((y[:n_up], k_up), (y[n_up:], k_dn)):
            if ys.shape[0] == 0:
                continue
            ph = ys @ ks.T
            A = jnp.concatenate([jnp.ones((ys.shape[0], 1)),
                                 jnp.cos(ph), jnp.sin(ph)], 1)
            s, l = jnp.linalg.slogdet(A)
            sign, logabs = sign * s, logabs + l
        return sign, logabs

    def apply_fn(params, x):
        params = {k: jnp.asarray(v, dtype=jnp.float64) for k, v in params.items()}
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn
