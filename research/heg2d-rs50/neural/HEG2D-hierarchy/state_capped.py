# SPDX-License-Identifier: Apache-2.0
# Modified from HEG2D-transfer/state_ext_lean.py and state_ext_nj.py.
# Here the quadratic contribution is smoothly capped above 4 per electron.
# Memory-lean form of state_ext.py (same wave function, pair-list arithmetic and Horner polynomials, so the
# verifier's forward Laplacian under vmap needs far less memory at large N).
# Extended Slater-Jastrow-backflow state for QMBL's 2D electron gas (HEG2D, square cell, Gamma twist).
# Apache-2.0. Based on patunz/qmbl-heg2d state.py (Apache-2.0, commit 7ea9812); extended with the terms of
# jjoshua2/open-problems research/heg2d-rs50: a spin-resolved plane-wave Jastrow on the same G shells and a
# quadratic backflow-displacement Jastrow 0.5 w sum_i |y_i - r_i|^2. With the new parameters at zero it equals state.py.
#
# Contract (QMBL verifier, `--state jax:state.py:build`): build(instance) returns
# apply_fn(params, x) with x float64 of shape (batch, N * 2), Cartesian positions in bohr, the
# N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
# psi(R) = exp(J(R)) det[phi_k(y_i)]_up det[phi_k(y_i)]_dn
#   y_i  = r_i + sum_{j != i} eta_{s_i s_j}(r_ij) d_ij            (backflow, d_ij minimum image)
#   J    = sum_{i<j} u_{s_i s_j}(r_ij) + sum_{i<j} sum_s p_s sum_{G in shell s} cos(G . d_ij)
#   phi  = 1, cos(k . y), sin(k . y) for the closed-shell k of each spin (real orbitals).
# u and eta carry the factor (r - Lc)^3 for r < Lc = L / 2 and vanish beyond, so both are C^2 and
# only the nearest image enters: psi is periodic under r_i -> r_i + L e, antisymmetric within a
# spin. u satisfies the 2D Kato cusps: du/dr(0) = 1 (antiparallel), 1/3 (parallel).

import numpy as np
import jax
import jax.numpy as jnp

N_U = 8      # polynomial terms in u (per spin channel)
N_ETA = 8    # polynomial terms in eta (per spin channel)
N_P = 8      # shells of G in the plane-wave Jastrow (charge and spin)


def geometry(instance):
    if instance["model"] != "HEG2D" or instance["lattice"] != "square":
        raise ValueError("this state is written for HEG2D on the square cell")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    L = np.sqrt((n_up + n_dn) * np.pi) * rs
    return n_up, n_dn, L


def _closed_shell(ns, L):
    """The ns lowest |k|^2 of 2 pi / L * Z^2 as (k0 present, half-set of +-k pairs)."""
    m = np.array([(a, b) for a in range(-8, 9) for b in range(-8, 9)])
    e = np.sum(m ** 2, 1)
    order = np.lexsort((m[:, 1], m[:, 0], e))
    m, e = m[order], e[order]
    if ns and ns < len(e) and e[ns] == e[ns - 1]:
        raise ValueError(f"{ns} electrons do not fill a closed shell")
    occ = m[:ns]
    half = [v for v in occ if (v[0] > 0) or (v[0] == 0 and v[1] > 0)]
    has0 = any((v == 0).all() for v in occ)
    assert has0 + 2 * len(half) == ns
    return np.array(half, dtype=float).reshape(-1, 2) * (2 * np.pi / L)


def _g_shells(L, n_shells):
    m = np.array([(a, b) for a in range(-6, 7) for b in range(-6, 7)])
    e = np.sum(m ** 2, 1)
    shells = sorted(set(e[e > 0].tolist()))[:n_shells]
    G = [m[e == s] * (2 * np.pi / L) for s in shells]
    return G


# Range of the starting Jastrow, in units of sqrt(rs): read off the optimised u at rs = 5 and 10 (N = 26).
F_ANTI, F_PAR = 1.5, 2.4


def _u_start(gamma, F, Lc):
    """Free coefficients of u closest (least squares, 2D measure) to -gamma F exp(-r / F).

    With all coefficients zero the cusp term alone gives u = gamma r (1 - r / Lc)^3, which peaks at Lc / 4 with
    height ~ 0.1 gamma Lc: an attraction on the scale of the cell that grows like rs sqrt(N) and makes the
    electrons clump at low density. The target is repulsive and saturates on the scale of rs instead.
    """
    t = np.linspace(0.0, 1.0, 2001)
    c3 = Lc ** 3 * (t - 1) ** 3
    cols = [c3 * (1 + 3 * t)] + [c3 * t ** l for l in range(2, N_U + 1)]      # a_0, then b_l = a_l Lc^l
    rhs = -gamma * F * np.exp(-t * Lc / F) + gamma * Lc * (t - 1) ** 3 * t
    w = np.sqrt(t)
    sol = np.linalg.lstsq(np.stack(cols, 1) * w[:, None], rhs * w, rcond=None)[0]
    return np.concatenate([sol[:1], sol[1:] / Lc ** np.arange(2, N_U + 1)])


def init_params(instance):
    _, _, L = geometry(instance)
    s = np.sqrt(float(instance["params"]["rs"]))
    return {
        "u_par": _u_start(1.0 / 3.0, F_PAR * s, L / 2), "u_anti": _u_start(1.0, F_ANTI * s, L / 2),
        "eta_par": np.zeros(N_ETA), "eta_anti": np.zeros(N_ETA),
        "p": np.zeros(N_P), "ps": np.zeros(N_P), "w": np.zeros(1),
    }


def extend(params):
    """Pad a state.py parameter set (4 shells, no spin terms) to this state's shape."""
    q = {k: np.asarray(v) for k, v in params.items()}
    p = np.zeros(N_P); p[:len(q["p"])] = q["p"]; q["p"] = p
    q.setdefault("ps", np.zeros(N_P)); q.setdefault("w", np.zeros(1))
    if len(q["ps"]) < N_P:
        ps = np.zeros(N_P); ps[:len(q["ps"])] = q["ps"]; q["ps"] = ps
    return q


def build(instance):
    n_up, n_dn, L = geometry(instance)
    n = n_up + n_dn
    Lc = L / 2.0
    k_up = jnp.asarray(_closed_shell(n_up, L))
    k_dn = jnp.asarray(_closed_shell(n_dn, L))
    G = [jnp.asarray(g) for g in _g_shells(L, N_P)]
    spin = np.array([0] * n_up + [1] * n_dn)
    iu = np.triu_indices(n, 1)
    I, J_ = jnp.asarray(iu[0]), jnp.asarray(iu[1])
    same_p = spin[iu[0]] == spin[iu[1]]
    samej = jnp.asarray(same_p)
    sz = jnp.asarray(np.where(spin == 0, 1.0, -1.0))

    def horner_cut(r, C):
        # (r - Lc)^3 sum_l C[:, l] r^l for r < Lc, else 0; C is (pairs, terms), constant in x
        val = C[:, -1]
        for l in range(C.shape[1] - 2, -1, -1):
            val = val * r + C[:, l]
        return jnp.where(r < Lc, (r - Lc) ** 3 * val, 0.0)

    def u_coeffs(free, gamma):
        a0 = free[0]
        a1 = (3 * Lc ** 2 * a0 - gamma) / Lc ** 3
        return jnp.concatenate([free[:1], a1[None], free[1:]])

    def orbitals(y, k):
        ph = y @ k.T
        return jnp.concatenate([jnp.ones((y.shape[0], 1)), jnp.cos(ph), jnp.sin(ph)], axis=1)

    def single(params, x):
        r = x.reshape(n, 2)
        dp = r[I] - r[J_]
        dp = dp - L * jnp.round(dp / L)                             # minimum image, pairs i < j
        dist = jnp.sqrt(jnp.sum(dp ** 2, -1))
        Cu = jnp.where(samej[:, None], u_coeffs(params["u_par"], 1.0 / 3.0)[None, :], u_coeffs(params["u_anti"], 1.0)[None, :])
        J = jnp.sum(horner_cut(dist, Cu))
        # sum_{i<j} cos(G.d_ij) = (|rho_G|^2 - n) / 2 and sum_{i<j} s_i s_j cos(G.d_ij) = (|rho^s_G|^2 - n) / 2: O(n G), not O(n^2 G)
        for s, g in enumerate(G):
            ph = r @ g.T; co = jnp.cos(ph); si = jnp.sin(ph)
            c_all = 0.5 * (jnp.sum(jnp.sum(co, 0) ** 2 + jnp.sum(si, 0) ** 2) - n * g.shape[0])
            c_spin = 0.5 * (jnp.sum(jnp.sum(sz[:, None] * co, 0) ** 2 + jnp.sum(sz[:, None] * si, 0) ** 2) - n * g.shape[0])
            J = J + params["p"][s] * c_all + params["ps"][s] * c_spin
        Ce = jnp.where(samej[:, None], params["eta_par"][None, :], params["eta_anti"][None, :])
        e = horner_cut(dist, Ce)[:, None] * dp                      # eta_ij d_ij for i < j
        F = jnp.zeros((n, 2)).at[I].add(e).at[J_].add(-e)
        y = r + F
        w = 0.5 * params["w"][0] * jnp.sum(F * F, axis=1)
        tail = jnp.maximum(w - 4., 0.)
        J = J + jnp.sum(w - tail + tail / jnp.sqrt(1. + (tail / 4.) ** 2))
        sign, logabs = 1.0, J
        for ys, ks in ((y[:n_up], k_up), (y[n_up:], k_dn)):
            if ys.shape[0] == 0:
                continue
            s, l = jnp.linalg.slogdet(orbitals(ys, ks))
            sign, logabs = sign * s, logabs + l
        return sign, logabs

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        params["p"] = jnp.pad(params["p"], (0, 8 - params["p"].size))
        params.setdefault("ps", jnp.zeros(8))
        params.setdefault("w", jnp.zeros(1))
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn


def build_neural(instance):
    old = build(instance); pr = instance['params']; nu = int(pr['N_up']); n = nu + int(pr['N_dn'])
    L = float(np.sqrt(n * np.pi) * float(pr['rs']))
    centers = jnp.asarray([.18, .55, 1.05, 1.8, 3., 5.]); widths = jnp.asarray([.23, .34, .50, .75, 1.1, 1.6])
    spin = jnp.arange(n) < nu; same = spin[:, None] == spin[None, :]; off = ~jnp.eye(n, dtype=bool)

    def correction(p, x):
        x = x.reshape(n, 2) / L; d = x[:, None, :] - x[None, :, :]; s = n * jnp.sum(jnp.sin(jnp.pi * d) ** 2, axis=-1) / jnp.pi ** 2
        f = .5 * jnp.exp(-.5 * ((s[..., None] - centers) / widths) ** 2)
        q = jnp.concatenate((jnp.sum(jnp.where((same & off)[..., None], f, 0.), axis=1),
                             jnp.sum(jnp.where((~same & off)[..., None], f, 0.), axis=1)), axis=1)
        return jnp.sum(jnp.tanh(q @ p['nn_w'] + p['nn_b']) @ p['nn_a'])

    def fn(p, x):
        s, l = old(p, x)
        return s, l + jax.vmap(lambda y: correction(p, y))(x)
    return fn
