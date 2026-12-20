# SPDX-License-Identifier: Apache-2.0
"""114 balanced electrons, rs=20: transferred SJB base state (no reciprocal layer, no wavelength correction).

Base-only variant: the flat-profile arm reweighting at N=114 had ESS 0.016 and is not claimed;
this package is exactly the transferred Slater-Jastrow-backflow state whose energy was measured
directly (24 chains x 80, ESS 1.0). Params ps=0, w=0 (no spin-shell Jastrow, no capped quadratic term).
"""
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


def base_build(instance):
    n_up, n_dn, L = geometry(instance)
    n = n_up + n_dn
    Lc = None  # set per-params cutoff in single()
    k_up = jnp.asarray(_closed_shell(n_up, L))
    k_dn = jnp.asarray(_closed_shell(n_dn, L))
    G = [jnp.asarray(g) for g in _g_shells(L, N_P)]
    spin = np.array([0] * n_up + [1] * n_dn)
    iu = np.triu_indices(n, 1)
    I, J_ = jnp.asarray(iu[0]), jnp.asarray(iu[1])
    same_p = spin[iu[0]] == spin[iu[1]]
    samej = jnp.asarray(same_p)
    sz = jnp.asarray(np.where(spin == 0, 1.0, -1.0))

    def horner_cut(r, C, Lc):
        # (r - Lc)^3 sum_l C[:, l] r^l for r < Lc, else 0; C is (pairs, terms), constant in x
        val = C[:, -1]
        for l in range(C.shape[1] - 2, -1, -1):
            val = val * r + C[:, l]
        return jnp.where(r < Lc, (r - Lc) ** 3 * val, 0.0)

    def u_coeffs(free, gamma, Lc):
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
        Lc = params["cutoff"]
        Cu = jnp.where(samej[:, None], u_coeffs(params["u_par"], 1.0 / 3.0, Lc)[None, :], u_coeffs(params["u_anti"], 1.0, Lc)[None, :])
        J = jnp.sum(horner_cut(dist, Cu, Lc))
        # sum_{i<j} cos(G.d_ij) = (|rho_G|^2 - n) / 2 and sum_{i<j} s_i s_j cos(G.d_ij) = (|rho^s_G|^2 - n) / 2: O(n G), not O(n^2 G)
        for s, g in enumerate(G):
            ph = r @ g.T; co = jnp.cos(ph); si = jnp.sin(ph)
            c_all = 0.5 * (jnp.sum(jnp.sum(co, 0) ** 2 + jnp.sum(si, 0) ** 2) - n * g.shape[0])
            c_spin = 0.5 * (jnp.sum(jnp.sum(sz[:, None] * co, 0) ** 2 + jnp.sum(sz[:, None] * si, 0) ** 2) - n * g.shape[0])
            J = J + params["p"][s] * c_all + params["ps"][s] * c_spin
        Ce = jnp.where(samej[:, None], params["eta_par"][None, :], params["eta_anti"][None, :])
        e = horner_cut(dist, Ce, Lc)[:, None] * dp                      # eta_ij d_ij for i < j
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

def build(instance):
    p = instance["params"]
    if (int(p["N_up"]), int(p["N_dn"]), float(p["rs"])) != (57, 57, 20.0):
        raise ValueError("requires 114 balanced electrons at rs=20")
    return base_build(instance)
