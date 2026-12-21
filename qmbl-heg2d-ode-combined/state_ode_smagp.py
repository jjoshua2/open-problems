# SPDX-License-Identifier: Apache-2.0
"""Clean, exact-AD learnable multi-step ODE backflow + Onsager-Machlup action + s-wave Multi-AGP on 2D HEG.

Uses dense (n, n, 2) pairwise sums (no scatter-add) and shifts=[-1,0,1] (exact to 8e-26 in float64)
so XLA compilation and fwdlap 2nd-order AD are fast and exact.
"""
import os, sys
import numpy as np
from scipy.special import erf as erf_np, erfc as erfc_np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from jax.scipy.special import erf as erf_jnp, erfc as erfc_jnp

import state_s_magp_pf as SMP

MUSE_SPEED0 = np.array([
    0.5575843751195566, 1.1811846438141482, 1.6684659968201365,
    1.5747183074902131, 0.15245053304233658, -2.512054280256325,
], dtype=np.float64)

ODE_KEYS = ["ode_s_par", "ode_s_anti", "ode_w_amp"]


def add_ode_params(smagp_params, init_lam=0.0, init_amp=0.0):
    """Add 14 ODE-flow + conjugate-amplitude parameters on top of s_magp/combined params.

    Sign convention: explicit forward flow x <- x + (1/K) F(x) matches Muse's
    inverse flow recover(y/L, lam) when ode_s_par = ode_s_anti = -lam * MUSE_SPEED0.
    """
    p = {k: np.asarray(v, dtype=np.float64).copy() for k, v in smagp_params.items()}
    s_init = (-float(init_lam)) * MUSE_SPEED0
    p["ode_s_par"] = s_init.copy()
    p["ode_s_anti"] = s_init.copy()
    p["ode_w_amp"] = np.array([float(init_amp), float(init_amp)], dtype=np.float64)
    return p


def make_single(instance, xp=jnp, mode="s_magp", n_steps=4, scheme="euler", use_amp=True):
    assert scheme in ("euler", "rk2"), f"Unknown scheme {scheme}"
    is_jax = (xp is jnp)
    erf_fn = erf_jnp if is_jax else erf_np
    erfc_fn = erfc_jnp if is_jax else erfc_np

    pr = instance["params"]
    n_up, n_dn, rs = int(pr["N_up"]), int(pr["N_dn"]), float(pr["rs"])
    n = n_up + n_dn
    L = float(np.sqrt(np.pi * n) * rs)

    base_single = SMP.make_single(instance, xp=xp, mode=mode)

    tau50 = np.pi * 26.0 * (50.0 ** 2) / (2.0 * 5382.305237705831)
    t = tau50 * (rs / 50.0) ** 1.5
    p_fac = 1.0 + rs / 20.0
    s_ = p_fac * t
    alpha = L / (4.0 * np.sqrt(t))
    rate = n / 26.0

    beta_np = np.array([0.65, 1.0, 1.6, 2.5, 4.0, 6.5], dtype=np.float64)
    beta_c = xp.asarray(-4.0 * (np.pi ** 2) * rate * beta_np)
    # At |r|=1.5, exp(-4 pi^2 * 0.65 * 2.25) = 8e-26 << eps_f64
    shifts = xp.asarray(np.array([-1.0, 0.0, 1.0], dtype=np.float64))

    spin = np.array([0] * n_up + [1] * n_dn)
    offdiag_np = ~np.eye(n, dtype=bool)
    same_off = xp.asarray(((spin[:, None] == spin[None, :]) & offdiag_np).astype(np.float64))
    anti_off = xp.asarray(((spin[:, None] != spin[None, :]) & offdiag_np).astype(np.float64))

    i_np, k_np = np.triu_indices(n, 1)
    i_idx = xp.asarray(i_np)
    k_idx = xp.asarray(k_np)
    is_same_pair = ((i_np < n_up) == (k_np < n_up))
    gamma = xp.asarray(np.where(is_same_pair, 1.0 / 3.0, 1.0), dtype=np.float64)

    images2 = xp.asarray(
        np.array([(a, b) for a in range(-2, 3) for b in range(-2, 3) if a or b], dtype=np.float64)
    )
    images1 = xp.asarray(
        np.array([(a, b) for a in range(-1, 2) for b in range(-1, 2)], dtype=np.float64)
    )
    modes_np = np.array([(a, b) for a in range(8) for b in range(-7, 8) if a or b > 0], dtype=np.float64)
    hn = np.linalg.norm(modes_np, axis=1)
    weights = xp.asarray(erfc_np(np.pi * hn / 3.5) / hn)
    modes = xp.asarray(modes_np)

    v_np = np.array([(a, b) for a in range(16) for b in range(-15, 16) if a or b > 0], dtype=np.float64)
    gnorm = 2.0 * np.pi * np.linalg.norm(v_np, axis=1) / L
    q2 = (gnorm * rs) ** 2
    coeff = -s_ * 2.0 * np.pi / (L * L * gnorm) * erfc_np(2.0 * np.sqrt(t) * gnorm) * np.exp(-q2 / 4.0)
    wgt_np = coeff * (q2 / 4.0 - (q2 ** 2) / 48.0)
    keep = np.abs(wgt_np) > 1.0e-15
    v_wl = xp.asarray(v_np[keep])
    wgt_wl = xp.asarray(wgt_np[keep])

    inv_4sqrt_s = 1.0 / (4.0 * np.sqrt(s_))
    inv_4sqrt_t = 1.0 / (4.0 * np.sqrt(t))
    inv_rs4_sq = (4.0 / rs) ** 2
    pref_D = -np.pi / 156.0
    h_step = 1.0 / float(n_steps)

    def wrap_frac(d):
        m0 = xp.round(d)
        if is_jax:
            m0 = jax.lax.stop_gradient(m0)
        return d - m0

    def disp_field(X, s_par, s_anti):
        """Dense (n, n, 2) periodic displacement field F(X) — zero scatter-add, fast in fwdlap."""
        d = wrap_frac(X[:, None, :] - X[None, :, :])  # (n, n, 2)
        r = d[..., None] + shifts  # (n, n, 2, 3)
        r2 = r * r  # (n, n, 2, 3)
        # Contract over the 6 Gaussian widths cleanly without giant intermediates
        acc_par = xp.zeros((n, n, 2), dtype=np.float64)
        acc_anti = xp.zeros((n, n, 2), dtype=np.float64)
        for b in range(6):
            w = xp.exp(beta_c[b] * r2)  # (n, n, 2, 3)
            sums = xp.sum(w, axis=-1)   # (n, n, 2)
            wsum = xp.sum(w * r, axis=-1)  # (n, n, 2)
            term = wsum * sums[:, :, ::-1]  # (n, n, 2)
            acc_par = acc_par + s_par[b] * term
            acc_anti = acc_anti + s_anti[b] * term
        edge = pref_D * (acc_par * same_off[:, :, None] + acc_anti * anti_off[:, :, None])
        return xp.sum(edge, axis=1)  # (n, 2)

    def radial_cusp(X_bohr):
        """Quarter-radial Kato-cusp gauge in Bohr coordinates (n, 2)."""
        s = xp.sin((np.pi / L) * (X_bohr[i_idx] - X_bohr[k_idx]))
        d = (L / np.pi) * xp.sqrt(xp.sum(s ** 2, axis=-1))
        return xp.sum(gamma * d * xp.exp(-inv_rs4_sq * (d ** 2)))

    def smooth_ewald_P(X_frac):
        d = wrap_frac(X_frac[i_idx] - X_frac[k_idx])
        sep = xp.sqrt(xp.sum(d ** 2, axis=-1))
        rim = xp.sqrt(xp.sum((d[:, None, :] + images2[None, :, :]) ** 2, axis=-1))
        real = xp.sum((erf_fn(alpha * sep) - erf_fn(3.5 * sep)) / sep) + xp.sum(erfc_fn(3.5 * rim) / rim)
        phase = 2.0 * np.pi * (X_frac @ modes.T)
        rho2 = xp.sum(xp.cos(phase), axis=0) ** 2 + xp.sum(xp.sin(phase), axis=0) ** 2
        return -t * (real + weights @ (rho2 - n)) / L

    def flat_wavelength_corr(X_frac):
        d = wrap_frac(X_frac[i_idx] - X_frac[k_idx])
        rim1 = L * xp.sqrt(xp.sum((d[:, None, :] + images1[None, :, :]) ** 2, axis=-1))
        W = -s_ * xp.sum((erf_fn(rim1 * inv_4sqrt_s) - erf_fn(rim1 * inv_4sqrt_t)) / rim1)
        phase = 2.0 * np.pi * (X_frac @ v_wl.T)
        rho2 = xp.sum(xp.cos(phase), axis=0) ** 2 + xp.sum(xp.sin(phase), axis=0) ** 2
        return W + wgt_wl @ (rho2 - n)

    def single(params, y_bohr):
        Y = y_bohr.reshape(n, 2)
        X = Y / L
        s_par = params["ode_s_par"]
        s_anti = params["ode_s_anti"]

        for _ in range(n_steps):
            if scheme == "euler":
                X = X + h_step * disp_field(X, s_par, s_anti)
            else:
                k1 = disp_field(X, s_par, s_anti)
                k2 = disp_field(X + 0.5 * h_step * k1, s_par, s_anti)
                X = X + h_step * k2

        X_bohr = X * L
        sign, log_base = base_single(params, X_bohr.reshape(-1))
        dl = radial_cusp(Y) - radial_cusp(X_bohr)
        if use_amp:
            w_amp = params["ode_w_amp"]
            dl = dl + w_amp[0] * (p_fac * smooth_ewald_P(X)) + w_amp[1] * flat_wavelength_corr(X)
        return sign, log_base + dl

    return single


def build(instance, mode="s_magp", n_steps=4, scheme="euler", use_amp=True):
    single = make_single(instance, xp=jnp, mode=mode, n_steps=n_steps, scheme=scheme, use_amp=use_amp)
    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda xi: single(params, xi))(x)
    return apply_fn
