# SPDX-License-Identifier: Apache-2.0
# state_ext_lean.py extended with the neural Jastrow of nj.py (params nn_w (12,H), nn_b (H,), nn_a (H,)) and the fixed-feature
# neural backflow of nbf.py (param bf_c (6, 9)), any N_up, N_dn, rs. Generalises research/heg2d-rs50/neural/state_backflow.py
# (jjoshua2/open-problems, Apache-2.0; N = 26 there). Optional three-wave density Jastrow of j3.py (params c3, j3_tri, j3_vec).
# Optional V10 layer: v10 = [p1..p6, a1..a6, c, n], v10_lam2 (6), v10_sign, v10_k, v10_nsteps (len n).
# Without nn_* / bf_c / c3 / v8 / v9 / v10 it is exactly state_ext_lean.py. Optional V9 layer: v9 = [h, a2, c2, a1, c1, n], v9_lam1, v9_c, v9_sign, v9_afirst, v9_nsteps (len n).
# Optional V8 layer: v8 = [h, alpha, n], v8_lam2, v8_c, v8_sign, v8_nsteps (len n).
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
    same2 = jnp.asarray(spin[:, None] == spin[None, :]); off2 = ~jnp.eye(n, dtype=bool)
    NN_CENTERS = jnp.asarray([.18, .55, 1.05, 1.8, 3., 5.]); NN_WIDTHS = jnp.asarray([.23, .34, .50, .75, 1.1, 1.6])
    BF_BETA = jnp.asarray([.35, 1., 2.8]); _rng = np.random.default_rng(637881)
    BF_W = jnp.asarray(_rng.normal(0, .7 / np.sqrt(12), (12, 8))); BF_B = jnp.asarray(_rng.normal(0, .5, 8))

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
        # Codex smooth cap (HEG2D-hierarchy/state_capped.py, af21281): W_i = 0.5 w |F_i|^2 capped above 4, bound 8
        Wi = 0.5 * params["w"][0] * jnp.sum(F * F, axis=1)
        tail = jnp.maximum(Wi - 4., 0.)
        J = J + jnp.sum(Wi - tail + tail / jnp.sqrt(1. + (tail / 4.) ** 2))
        if "nn_w" in params:
            # neural Jastrow (nj.py) and fixed-feature neural backflow (nbf.py), in box units x = r / L
            xb = r / L; db = xb[:, None, :] - xb[None, :, :]
            sb = n * jnp.sum(jnp.sin(jnp.pi * db) ** 2, axis=-1) / jnp.pi ** 2
            fq = .5 * jnp.exp(-.5 * ((sb[..., None] - NN_CENTERS) / NN_WIDTHS) ** 2)
            q = jnp.concatenate((jnp.sum(jnp.where((same2 & off2)[..., None], fq, 0.), axis=1),
                                 jnp.sum(jnp.where((~same2 & off2)[..., None], fq, 0.), axis=1)), axis=1)
            J = J + jnp.sum(jnp.tanh(q @ params["nn_w"] + params["nn_b"]) @ params["nn_a"])
            if "bf_c" in params:
                ff = jnp.exp(-sb[..., None] * BF_BETA); uv = jnp.sin(2 * jnp.pi * db) / (2 * jnp.pi)
                v = ff[..., None] * uv[:, :, None, :]
                v = jnp.concatenate((jnp.sum(jnp.where((same2 & off2)[..., None, None], v, 0.), axis=1),
                                     jnp.sum(jnp.where((~same2 & off2)[..., None, None], v, 0.), axis=1)), axis=1)
                h = jnp.concatenate((jnp.ones((n, 1)), jnp.tanh(q @ BF_W + BF_B)), axis=1)
                y = y + L * jnp.sum(v * (h @ params["bf_c"].T)[..., None], axis=1)
        if "c3" in params:
            # three-wave density Jastrow (j3.py): sum_t c3[orbit] Re[rho_a rho_b rho_c], rho_k = n^-1/2 sum_i exp(i k.r_i),
            # spin slots (type 1: a, b spin) use rho^s = rho_up - rho_dn. Triad table j3_tri (a, b, c, type, orbit), vectors j3_vec (integer m).
            tri = params["j3_tri"].astype(jnp.int32); ph = (r / L) @ (2 * jnp.pi * params["j3_vec"]).T
            co = jnp.cos(ph); si = jnp.sin(ph); rq = jnp.sqrt(1.0 * n)
            rcR = jnp.sum(co, 0) / rq; rcI = jnp.sum(si, 0) / rq; rsR = sz @ co / rq; rsI = sz @ si / rq
            ty = tri[:, 3] == 1
            aR = jnp.where(ty, rsR[tri[:, 0]], rcR[tri[:, 0]]); aI = jnp.where(ty, rsI[tri[:, 0]], rcI[tri[:, 0]])
            bR = jnp.where(ty, rsR[tri[:, 1]], rcR[tri[:, 1]]); bI = jnp.where(ty, rsI[tri[:, 1]], rcI[tri[:, 1]])
            cR = rcR[tri[:, 2]]; cI = rcI[tri[:, 2]]
            J = J + jnp.sum(params["c3"][tri[:, 4]] * (aR * bR * cR - aR * bI * cI - aI * bR * cI - aI * bI * cR))
        if "v8" in params:
            # V8 real-space Gaussian response (v8.py): determinant coordinates z <- z + s h grad U(z), len(v8_nsteps) steps (box units),
            # amplitude -2 alpha U(x) at the physical positions; U = c sum_{i,j} sum_m exp(-|x_i - x_j + m|^2 / lam2) - n/2 (images -1, 0, 1).
            lam2 = params["v8_lam2"]; cc = params["v8_c"]; hh = params["v8"][0]; al = params["v8"][1]; sg = params["v8_sign"]

            def kern(xb):
                d = xb[:, None, :] - xb[None, :, :]; d = d - jnp.round(d); rr = d[..., None] + jnp.arange(-1, 2)
                wg = jnp.exp(-rr * rr / lam2); zz = wg.sum(-1)
                U = cc * jnp.sum(zz[..., 0] * zz[..., 1]) - n / 2.
                g = 2 * cc * jnp.sum((-2 * rr / lam2 * wg).sum(-1) * zz[..., ::-1], axis=1)
                return U, g
            yb = y / L
            for _ in range(params["v8_nsteps"].shape[0]):
                yb = yb + sg * hh * kern(yb)[1]
            y = yb * L
            J = J - 2 * al * kern(r / L)[0]
        if "v9" in params:
            # V9 path layer (v9.py, Codex HEG2D-path): determinant coordinates z <- z + s h grad U_2(z), n = len(v9_nsteps) steps (box units);
            # amplitude on its own path p_0 = r/L, p_{j+1} = p_j + s h grad U_2(p_j): -2 [a2 U2(p_a) + c2 M2 + a1 U1(p_a) + c1 M1], p_a = p_n
            # (v9_afirst = 0) or p_0, M_b = mean of U_b(p_1..p_{n-1}); U_b = c sum_{i,j} sum_m exp(-|x_i - x_j + m|^2 b / v9_lam1) - n/2.
            l1 = params["v9_lam1"]; c9 = params["v9_c"]; vv = params["v9"]; s9 = params["v9_sign"]; af = params["v9_afirst"]
            ns = params["v9_nsteps"].shape[0]

            def kern9(xb, lam2):
                d = xb[:, None, :] - xb[None, :, :]; d = d - jnp.round(d); rr = d[..., None] + jnp.arange(-1, 2)
                wg = jnp.exp(-rr * rr / lam2); zz = wg.sum(-1)
                U = c9 * jnp.sum(zz[..., 0] * zz[..., 1]) - n / 2.
                g = 2 * c9 * jnp.sum((-2 * rr / lam2 * wg).sum(-1) * zz[..., ::-1], axis=1)
                return U, g
            yb = y / L
            for _ in range(ns):
                yb = yb + s9 * vv[0] * kern9(yb, l1 / 2)[1]
            y = yb * L
            pb = r / L; A9 = 0.
            for st in range(ns + 1):
                U2, g2 = kern9(pb, l1 / 2); U1 = kern9(pb, l1)[0]
                wa = jnp.where(af > .5, 1. if st == 0 else 0., 1. if st == ns else 0.); wm = (1. / (ns - 1)) if 0 < st < ns else 0.
                A9 = A9 + (wa * vv[1] + wm * vv[2]) * U2 + (wa * vv[3] + wm * vv[4]) * U1
                if st < ns:
                    pb = pb + s9 * vv[0] * g2
            J = J - 2 * A9
        if "v10" in params:
            # V10 six-scale displacement (v10.py, Codex HEG2D-coupled compact): widths lam2_b = v10_lam2[b] (box units), g_b = lam2_b grad U_b / 48,
            # D = sum_b p_b g_b; determinant coordinates z <- z + s D(z) / 3, n = len(v10_nsteps) steps; amplitude at the physical positions
            # sum_b a_b U_b(x) + c K |D(x)|^2, U_b = (2 pi/26) sum_{i,j} sum_m exp(-|x_i - x_j + m|^2 / lam2_b) - n/2.
            vv = params["v10"]; l10 = params["v10_lam2"]; s10 = params["v10_sign"]; K10 = params["v10_k"]; ns10 = params["v10_nsteps"].shape[0]

            def fields10(xb):
                d = xb[:, None, :] - xb[None, :, :]; d = d - jnp.round(d); rr = d[..., None] + jnp.arange(-1, 2)
                wg = jnp.exp(-rr[None] ** 2 / l10[:, None, None, None, None]); zz = wg.sum(-1)
                U = 2 * jnp.pi / 26 * jnp.sum(zz[..., 0] * zz[..., 1], axis=(1, 2)) - n / 2.
                g = 2 * (2 * jnp.pi / 26) * jnp.sum((-2 * rr[None] / l10[:, None, None, None, None] * wg).sum(-1) * zz[..., ::-1], axis=2)
                return U, g * (l10 / 48.)[:, None, None]
            yb = y / L
            for _ in range(ns10):
                yb = yb + s10 / 3. * jnp.tensordot(vv[:6], fields10(yb)[1], axes=1)
            y = yb * L
            U10, g10 = fields10(r / L); D10 = jnp.tensordot(vv[:6], g10, axes=1)
            J = J + jnp.sum(vv[6:12] * U10) + vv[12] * K10 * jnp.sum(D10 * D10)
        sign, logabs = 1.0, J
        for ys, ks in ((y[:n_up], k_up), (y[n_up:], k_dn)):
            if ys.shape[0] == 0:
                continue
            s, l = jnp.linalg.slogdet(orbitals(ys, ks))
            sign, logabs = sign * s, logabs + l
        return sign, logabs

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn
