# SPDX-License-Identifier: Apache-2.0
# Local parallel backflow repair, derived from HEG2D-hierarchy/state_capped.py.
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


from state_capped import geometry, _closed_shell, _g_shells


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
        slope = 3 * Lc**2 * Ce[:,0] - Lc**3 * Ce[:,1]
        cutoff = 0.08 * instance["params"]["rs"]
        core = dist * jnp.maximum(1 - dist / cutoff, 0.)**3
        eta = horner_cut(dist, Ce) - jnp.where(samej, slope * core, 0.)
        e = eta[:, None] * dp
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
