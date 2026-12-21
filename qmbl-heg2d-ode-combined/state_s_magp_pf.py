# SPDX-License-Identifier: Apache-2.0
"""Self-contained s-wave Multi-AGP + Short-Range Triplet Pfaffian extension on 2D Frontier AGP-Singlet.

Drops the hurting d-wave channels and uses exact residual linear combinations of determinants/Pfaffians
so channel weights do not saturate at w/(1+w) -> 1:
  S = d0
      + w_s[0] * T_bcs
      + w_s[1] * (T_wig - d0)
      + w_s[2] * T_bf
      + w_s[3] * (T_env - d0)
      + w_p[0] * (pf_sgn * P_short - d0)
      + w_p[1] * (pf_sgn * P_mid - d0)

Supports mode in {"s_magp", "pf_res", "combined"} with exact zero-init parity (<1e-14),
exact NumPy parity, exact same-spin antisymmetry, spin-swap, translation, periodicity, D_4 symmetry,
and strictly C^infty periodic terms (no hardcoded paths).
"""
import os, sys
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from base_agp import make_base_core, stop_grad, H_NODE, H_EDGE


@jax.jit
def _pfaffian_sign_jax(A):
    """Exact sign of Pf(A) for 2n x 2n real skew-symmetric A via Parlett-Reid with pivoting."""
    n = A.shape[0]
    M = A
    sign = jnp.float64(1.0)
    for i in range(0, n - 1, 2):
        col = jnp.abs(M[i + 1:, i])
        kp = jnp.argmax(col) + i + 1
        def do_swap(args):
            M_, s_ = args
            M_ = M_.at[jnp.array([i + 1, kp]), :].set(M_[jnp.array([kp, i + 1]), :])
            M_ = M_.at[:, jnp.array([i + 1, kp])].set(M_[:, jnp.array([kp, i + 1])])
            return M_, -s_
        M, sign = jax.lax.cond(kp != i + 1, do_swap, lambda a: a, (M, sign))
        piv = M[i, i + 1]
        sign = sign * jnp.sign(piv)
        if i + 2 < n:
            u = M[i, i + 2:] / piv
            v = M[i + 1, i + 2:]
            M = M.at[i + 2:, i + 2:].add(jnp.outer(v, u) - jnp.outer(u, v))
    return sign


def _pfaffian_sign_np(A):
    n = A.shape[0]
    M = np.array(A, dtype=np.float64, copy=True)
    sign = 1.0
    for i in range(0, n - 1, 2):
        kp = int(np.argmax(np.abs(M[i + 1:, i]))) + i + 1
        if kp != i + 1:
            M[[i + 1, kp], :] = M[[kp, i + 1], :]
            M[:, [i + 1, kp]] = M[:, [kp, i + 1]]
            sign = -sign
        piv = M[i, i + 1]
        sign *= float(np.sign(piv))
        if i + 2 < n:
            u = M[i, i + 2:] / piv
            v = M[i + 1, i + 2:]
            M[i + 2:, i + 2:] += np.outer(v, u) - np.outer(u, v)
    return sign


def _pf_scaled(A, scale, xp):
    As = A * scale
    if xp is jnp:
        s = jax.lax.stop_gradient(_pfaffian_sign_jax(jax.lax.stop_gradient(As)))
    else:
        s = _pfaffian_sign_np(As)
    _, ld = xp.linalg.slogdet(As)
    return s * xp.exp(0.5 * ld)


def add_params(base_params, mode="combined"):
    assert mode in ("s_magp", "pf_res", "combined"), f"Unknown mode {mode}"
    p = {k: np.asarray(v, dtype=np.float64).copy() for k, v in base_params.items()}
    if mode in ("s_magp", "combined"):
        p["smagp_w"] = np.zeros(4, dtype=np.float64)
        # Ch 0: s-wave shell-shifted BCS AGP
        p["magp_s4"] = np.array([-0.20, -0.30, 0.35, 0.30, 0.20], dtype=np.float64)
        # Ch 1: s-wave localized Wigner-core Gaussian AGP
        p["magp_s5"] = np.array([0.60, -0.35, 0.15], dtype=np.float64)
        # Ch 2: s-wave backflow-shifted AGP
        p["magp_bf6"] = np.array([0.35, 0.25], dtype=np.float64)
        # Ch 3: s-wave environment-modulated AGP
        rng = np.random.default_rng(263007)
        p["magp_env7_n"] = rng.normal(0.0, 0.18, size=(H_NODE,))
        p["magp_env7_e"] = rng.normal(0.0, 0.25, size=(H_EDGE,))
    if mode in ("pf_res", "combined"):
        p["pf_w"] = np.zeros(2, dtype=np.float64)
        # Triplet Gaussian amplitudes for w = 0.8 rs (short) and w = 1.5 rs (mid)
        p["pf_amp"] = np.array([1.50, 1.00], dtype=np.float64)
    return p


def make_single(instance, xp=jnp, mode="combined"):
    assert mode in ("s_magp", "pf_res", "combined"), f"Unknown mode {mode}"
    core, meta = make_base_core(instance, xp=xp)
    n_up = meta["n_up"]
    rs = meta["rs"]
    L = meta["L"]
    k0 = 2.0 * np.pi / L
    pi_over_L = meta["pi_over_L"]
    L_over_pi_sq = meta["L_over_pi_sq"]
    const_log_offset = meta["const_log_offset"]
    fs_shells = meta["fs_shells"]
    inv_2w2 = meta["inv_2w2"]

    inv_2w2_c1 = 1.0 / (2.0 * (0.65 * rs) ** 2)
    inv_2w2_c2 = 1.0 / (2.0 * (1.4 * rs) ** 2)
    inv_2w2_c3 = 1.0 / (2.0 * (2.5 * rs) ** 2)

    inv_2w2_p1 = 1.0 / (2.0 * (0.8 * rs) ** 2)
    inv_2w2_p2 = 1.0 / (2.0 * (1.5 * rs) ** 2)
    off_ss = xp.asarray(~np.eye(n_up, dtype=bool))
    pf_sgn = -1.0 if ((n_up * (n_up - 1) // 2) % 2 == 1) else 1.0

    def build_A(F_uu, F_dd, G0):
        top = xp.concatenate([F_uu, G0], axis=1)
        bot = xp.concatenate([-G0.T, F_dd], axis=1)
        return xp.concatenate([top, bot], axis=0)

    def single(params, x):
        c = core(params, x)
        J = c["J"]
        G0 = c["G0"]
        r2_per = c["r2_per"]
        g1_kern = c["g1_kern"]

        _, l0 = xp.linalg.slogdet(G0)
        l0_sg = stop_grad(l0, xp)
        scale = xp.exp(-l0_sg / n_up)

        d0 = xp.linalg.det(G0 * scale)
        S = d0

        if mode in ("s_magp", "combined"):
            ws = params["smagp_w"]
            # Ch 0: s-wave shell-shifted BCS AGP (nearly orthogonal to d0)
            s4 = params["magp_s4"]
            fs_cos = c["fs_cos"]
            bcs_cos = c["bcs_cos"]
            G4 = G0 + s4[0] * fs_cos[1] + s4[1] * fs_cos[2] + s4[2] * fs_cos[3] + s4[3] * bcs_cos[0] + s4[4] * bcs_cos[1]
            S = S + ws[0] * xp.linalg.det(G4 * scale)

            # Ch 1: s-wave localized Wigner-core Gaussian AGP (residual form)
            s5 = params["magp_s5"]
            G5 = (
                G0
                + s5[0] * xp.exp(-r2_per * inv_2w2_c1)
                + s5[1] * xp.exp(-r2_per * inv_2w2_c2)
                + s5[2] * xp.exp(-r2_per * inv_2w2_c3)
            )
            S = S + ws[1] * (xp.linalg.det(G5 * scale) - d0)

            # Ch 2: s-wave backflow-shifted AGP
            bf6 = params["magp_bf6"]
            y_alt = c["r"] + (1.0 + bf6[0]) * (c["y"] - c["r"])
            dq_alt = y_alt[:n_up, None, :] - y_alt[None, n_up:, :]
            G6 = xp.ones((n_up, n_up), dtype=xp.float64)
            for s_idx in range(1, 4):
                ks = fs_shells[s_idx]
                G6 = G6 + 2.0 * xp.sum(xp.cos(xp.einsum("ijd,kd->ijk", dq_alt, ks)), axis=-1)
            r2_alt = L_over_pi_sq * xp.sum(xp.sin(pi_over_L * dq_alt) ** 2, axis=-1)
            G6 = G6 + (params["agp_g1"][0] + bf6[1]) * xp.exp(-r2_alt * inv_2w2)
            S = S + ws[2] * xp.linalg.det(G6 * scale)

            # Ch 3: s-wave environment-modulated AGP (residual form)
            z_node = c["z_node"]
            en = 1.0 + z_node @ params["magp_env7_n"]
            G7 = G0 + (en[:n_up, None] * en[None, n_up:] - 1.0) * g1_kern + (c["m_ud"] @ params["magp_env7_e"]) * g1_kern
            S = S + ws[3] * (xp.linalg.det(G7 * scale) - d0)

        if mode in ("pf_res", "combined"):
            wp = params["pf_w"]
            amp = params["pf_amp"]
            y = c["y"]
            dq_uu = y[:n_up, None, :] - y[None, :n_up, :]
            dq_dd = y[n_up:, None, :] - y[None, n_up:, :]
            r2_uu = L_over_pi_sq * xp.sum(xp.sin(pi_over_L * dq_uu) ** 2, axis=-1)
            r2_dd = L_over_pi_sq * xp.sum(xp.sin(pi_over_L * dq_dd) ** 2, axis=-1)

            def pf_resid(Fu_x, Fd_x, Fu_y, Fd_y):
                Ax = build_A(Fu_x, Fd_x, G0)
                Ay = build_A(Fu_y, Fd_y, G0)
                P = 0.5 * (_pf_scaled(Ax, scale, xp) + _pf_scaled(Ay, scale, xp))
                return pf_sgn * P - d0

            # Pf Ch 0: short-range localized triplet Gaussian (w = 0.8 rs)
            gu1 = xp.exp(-r2_uu * inv_2w2_p1) * off_ss
            gd1 = xp.exp(-r2_dd * inv_2w2_p1) * off_ss
            S = S + wp[0] * pf_resid(
                amp[0] * xp.sin(k0 * dq_uu[..., 0]) * gu1,
                amp[0] * xp.sin(k0 * dq_dd[..., 0]) * gd1,
                amp[0] * xp.sin(k0 * dq_uu[..., 1]) * gu1,
                amp[0] * xp.sin(k0 * dq_dd[..., 1]) * gd1,
            )

            # Pf Ch 1: mid-range localized triplet Gaussian (w = 1.5 rs)
            gu2 = xp.exp(-r2_uu * inv_2w2_p2) * off_ss
            gd2 = xp.exp(-r2_dd * inv_2w2_p2) * off_ss
            S = S + wp[1] * pf_resid(
                amp[1] * xp.sin(k0 * dq_uu[..., 0]) * gu2,
                amp[1] * xp.sin(k0 * dq_dd[..., 0]) * gd2,
                amp[1] * xp.sin(k0 * dq_uu[..., 1]) * gu2,
                amp[1] * xp.sin(k0 * dq_dd[..., 1]) * gd2,
            )

        sign_tot = xp.sign(S)
        log_tot = l0_sg + 0.5 * xp.log(S * S)
        return sign_tot, J + log_tot - const_log_offset

    return single


def build(instance, mode="combined"):
    single = make_single(instance, xp=jnp, mode=mode)
    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda xi: single(params, xi))(x)
    return apply_fn
