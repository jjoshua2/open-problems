# SPDX-License-Identifier: Apache-2.0
"""114 balanced electrons (57+57), simple-cubic cell, rs=0.5:
Slater-Jastrow-backflow, 36-parameter patunz form (u_par, u_anti,
eta_par, eta_anti: 8 polynomial terms each with 3D Kato cusps
u'(0)=1/4 parallel, 1/2 antiparallel; p: 4 G-shell plane-wave
Jastrow), radial cutoff Lc = 1.628612 bohr (density-rescaled x0.25
from the sc114 rs=2 Lc=6.514446; L=3.908119, Lc<L/2 so u/eta are
smooth periodic). Parameters: optimized sc114 rs=2 final radial
u/eta density-rescaled (r -> r/4 profile) with amplitude scaling
arm recorded in README/log, p-shells reset to 0, then SR rounds at
this cell (theta = average of SR iterates from it>=7).
Three-body term: 12 spin-blind spherical-harmonic features S_(l,w),
l=1..4, widths w = 0.55/0.75/0.95 Lc, envelope
g_w(r) = exp(-r^2/(2 w^2)) (1-exp(-r^2/(2 r0^2)))^2 (1-r^2/Lc^2)^3
for r < Lc else 0, r0 = 0.30 Lc; c3 coefficients as packaged
(screening outcome in README/log). Geometry/code adapted from the
packaged sc114 rs=2 state.
Prepared by Muse Spark via Muse at account owner's direction.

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
    if (n_up, n_dn, rs) != (57, 57, 0.5):
        raise ValueError("this checkpoint is fitted for sc 57+57 at rs=0.5 only")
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


def _legendre_coeffs(l):
    return [(l - 2 * k,
             ((-1) ** k) * math.comb(l, k) * math.comb(2 * l - 2 * k, l)
             / float(1 << l))
            for k in range(l // 2 + 1)]


def _solid_harmonics(u, ls=LS):
    """Real solid harmonics R_lm(u), addition theorem sum_m R(u)R(v)
    = |u|^l |v|^l P_l(cos angle). u: (..., 3). Returns dict l -> (..., 2l+1)."""
    x, y, z = u[..., 0], u[..., 1], u[..., 2]
    r2 = x * x + y * y + z * z
    maxl = max(ls)
    zp = [jnp.ones_like(z)]
    rp = [jnp.ones_like(r2)]
    for _ in range(maxl):
        zp.append(zp[-1] * z)
        rp.append(rp[-1] * r2)
    cm = [jnp.ones_like(x)]
    sm = [jnp.zeros_like(x)]
    for _ in range(maxl):
        cm.append(x * cm[-1] - y * sm[-1])
        sm.append(y * cm[-2] + x * sm[-1])
    res = {}
    for l in ls:
        comps = []
        for m in range(l + 1):
            q = jnp.zeros_like(z)
            for p, c in _legendre_coeffs(l):
                if p >= m:
                    q = q + c * math.perm(p, m) * zp[p - m] * rp[(l - m - (p - m)) // 2]
            if m == 0:
                comps.append(q)
            else:
                norm = math.sqrt(2 * math.factorial(l - m) / math.factorial(l + m))
                comps.append(norm * q * cm[m])
                comps.append(norm * q * sm[m])
        res[l] = jnp.stack(comps, -1)
    return res


def build(instance):
    n_up, n_dn, L = geometry(instance)
    n = n_up + n_dn
    lc = 1.6286115993730805  # density-rescaled sc114 rs=2 Lc x0.25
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

    def features(x):
        r = x.reshape(n, 3)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d * d, -1)
        r0 = R0_FRAC * lc
        damp = (1.0 - jnp.exp(-r2 / (2.0 * r0 * r0))) ** 2
        cut = jnp.where(off & (r2 < lc ** 2), damp * (1.0 - r2 / lc ** 2) ** 3, 0.0)
        harm = _solid_harmonics(d / lc)
        out = []
        for wf in W_FRAC:
            w = wf * lc
            g = jnp.exp(-r2 / (2.0 * w * w)) * cut
            for l in LS:
                t = (g * (1.0 / wf) ** l)[..., None] * harm[l]
                zi = jnp.sum(t, axis=1)
                out.append(-(jnp.sum(zi * zi) - jnp.sum(t * t)) / n)
        return jnp.stack(out)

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
        logabs = logabs + jnp.dot(params["c3"], features(x))
        return sign, logabs

    def apply_fn(params, x):
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn
