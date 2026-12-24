# Slater-Jastrow-backflow Wigner crystal state for QMBL HEG3D bcc_64 (Gamma twist).
# Apache-2.0.
#
# Contract (QMBL verifier, `--state jax:state_bcc64.py:build`): build(instance) returns
# apply_fn(params, x) with x float64 of shape (batch, N * 3), Cartesian positions in bohr, the
# N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
# psi(R) = exp(J_1(R) + J_2(R)) det[phi_I(y_i)]_up det[phi_J(y_j)]_dn
#   phi_I(y) = sum_T exp(-alpha |y - R_I + T|^2)   (periodic Gaussian on 64 bcc sites)
#   y_i      = r_i + sum_{j != i} eta_{s_i s_j}(r_ij) d_ij
#   J_1      = sum_i sum_s w_s sum_{K in CF shell s} cos(K . r_i)
#   J_2      = sum_{i<j} u_{s_i s_j}(r_ij) + sum_{i<j} sum_s p_{s_i s_j, s} sum_{G in shell s} cos(G . d_ij)
# All radial cutoffs use dimensionless t = r / Lc with Lc = 0.99 * R_in (inscribed sphere of the
# bcc Wigner-Seitz cell) so u and eta are C^2, strictly periodic, and single-image exact.

import numpy as np
import jax
import jax.numpy as jnp

N_U = 8       # polynomial terms in u (per spin channel)
N_ETA = 8     # polynomial terms in eta (per spin channel)
N_P = 6       # shells of cell reciprocal vectors G in 2-body plane-wave Jastrow
N_CF = 4      # shells of crystal reciprocal vectors K = 4 G in 1-body crystal-field Jastrow

_UNIT_BCC = np.array([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]], dtype=float)
_SHIFTS_M = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)], dtype=float)


def geometry(instance):
    if instance["model"] != "HEG3D" or instance["lattice"] != "bcc":
        raise ValueError("this state is written for HEG3D on the bcc cell")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    n = n_up + n_dn
    if n != 64:
        raise ValueError(f"expected N=64 bcc crystal, got {n}")
    omega = n * (4.0 * np.pi / 3.0) * rs ** 3
    s = (omega / abs(np.linalg.det(_UNIT_BCC))) ** (1.0 / 3.0)
    A = _UNIT_BCC * s
    B = 2.0 * np.pi * np.linalg.inv(A).T
    r_in = 0.5 * s * np.sqrt(3.0) / 2.0   # half shortest bcc lattice vector = s*sqrt(3)/4
    return n_up, n_dn, rs, A, B, r_in


def _bcc_sites(A, n_up, n_dn):
    """64 bcc Wigner crystal sites in the 4x4x4 primitive bcc supercell."""
    up_sites, dn_sites = [], []
    for i in range(4):
        for j in range(4):
            for k in range(4):
                pos = (i * A[0] + j * A[1] + k * A[2]) / 4.0
                if n_dn == 0:
                    up_sites.append(pos)
                elif (i + j + k) % 2 == 0:
                    up_sites.append(pos)
                else:
                    dn_sites.append(pos)
    up_arr = np.array(up_sites, dtype=float).reshape(-1, 3)
    dn_arr = np.array(dn_sites, dtype=float).reshape(-1, 3)
    assert up_arr.shape[0] == n_up and dn_arr.shape[0] == n_dn
    return up_arr, dn_arr


def _g_shells(B, n_shells, scale=1.0):
    """First n_shells nonzero |G|^2 shells of scale * (m @ B) (half-space +G only for cos)."""
    m = np.array([(a, b, c) for a in range(-4, 5) for b in range(-4, 5) for c in range(-4, 5)])
    G_all = (m @ B) * scale
    g2 = np.round(np.sum(G_all ** 2, axis=1), 10)
    # keep one of each +-m pair (lexicographically positive)
    pos = np.array([tuple(v) > (0, 0, 0) for v in m])
    G_pos, g2_pos = G_all[pos], g2[pos]
    # group shells by relative tolerance
    order = np.argsort(g2_pos)
    G_pos, g2_pos = G_pos[order], g2_pos[order]
    shells = []
    i = 0
    while i < len(g2_pos) and len(shells) < n_shells:
        g0 = g2_pos[i]
        j = i + 1
        while j < len(g2_pos) and abs(g2_pos[j] - g0) <= 1e-6 * max(1.0, g0):
            j += 1
        shells.append(G_pos[i:j])
        i = j
    return shells


def _u_start_dimless(gamma, F, Lc):
    """Dimensionless free coefficients c_l in u(t) = (t - 1)^3 * sum_l c_l t^l, t = r / Lc.
    Exact 3D Kato cusp: du/dr(0) = gamma => du/dt(0) = gamma * Lc => c_1 = 3 c_0 - gamma * Lc.
    Fits -gamma * F * exp(-r / F) by least squares on t in [0, 1].
    """
    t = np.linspace(0.0, 1.0, 2001)
    c3 = (t - 1.0) ** 3
    cols = [c3 * (1.0 + 3.0 * t)] + [c3 * (t ** l) for l in range(2, N_U + 1)]
    rhs = -gamma * F * np.exp(-t * Lc / F) + gamma * Lc * c3 * t
    sol = np.linalg.lstsq(np.stack(cols, axis=1), rhs, rcond=None)[0]
    return sol


def init_params(instance):
    n_up, n_dn, rs, A, B, r_in = geometry(instance)
    Lc = 0.99 * r_in
    A_rpa = np.sqrt(rs ** 3 / 3.0)
    # Harmonic Wigner crystal Gaussian exponent: alpha ~ 0.00015 * (100 / rs)^(3/2)
    alpha0 = 0.5 * (rs ** -1.5)  # exact Gauss-law Einstein exponent omega_ein/2
    return {
        "log_alpha": np.array(np.log(alpha0), dtype=float),
        "u_par": _u_start_dimless(0.25, min(np.sqrt(2.0 * A_rpa), Lc / 3.0), Lc),
        "u_anti": _u_start_dimless(0.5, min(np.sqrt(A_rpa), Lc / 3.0), Lc),
        "eta_par": np.zeros(N_ETA, dtype=float),
        "eta_anti": np.zeros(N_ETA, dtype=float),
        "p_par": np.zeros(N_P, dtype=float),
        "p_anti": np.zeros(N_P, dtype=float),
        "w_cf": np.zeros(N_CF, dtype=float),
    }


def build(instance):
    n_up, n_dn, rs, A, B, r_in = geometry(instance)
    n = n_up + n_dn
    Lc = 0.99 * r_in
    A_j = jnp.asarray(A)
    A_inv_j = jnp.asarray(np.linalg.inv(A))
    shifts_j = jnp.asarray(_SHIFTS_M @ A)  # (27, 3)

    R_up_np, R_dn_np = _bcc_sites(A, n_up, n_dn)
    R_up = jnp.asarray(R_up_np)
    R_dn = jnp.asarray(R_dn_np)

    G_shells = [jnp.asarray(g) for g in _g_shells(B, N_P, scale=1.0)]
    K_shells = [jnp.asarray(k) for k in _g_shells(B, N_CF, scale=4.0)]

    spin = np.array([0] * n_up + [1] * n_dn)
    same = jnp.asarray(spin[:, None] == spin[None, :])
    offdiag = jnp.asarray(~np.eye(n, dtype=bool))
    iu = np.triu_indices(n, 1)
    same_p = same[iu]

    def ws_min_image(d):
        """Exact Wigner-Seitz minimum image via stop_gradient shift selection."""
        f = d @ A_inv_j
        d0 = d - jnp.round(f) @ A_j
        # Choose shift minimizing |d0 + T|^2 without differentiating through argmin
        cand = jax.lax.stop_gradient(d0)[..., None, :] + shifts_j
        idx = jnp.argmin(jnp.sum(cand ** 2, axis=-1), axis=-1)
        best_shift = shifts_j[idx]
        return d0 + best_shift

    def poly_cut_t(t, c):
        # (t - 1)^3 sum_l c_l t^l for t < 1, else 0
        pw = t[..., None] ** jnp.arange(c.shape[-1])
        val = jnp.sum(c * pw, axis=-1)
        return jnp.where(t < 1.0, ((t - 1.0) ** 3) * val, 0.0)

    def u_coeffs_t(free, gamma):
        c0 = free[0]
        c1 = 3.0 * c0 - gamma * Lc
        return jnp.concatenate([free[:1], c1[None], free[1:]])

    def periodic_gauss_orbitals(y, sites, alpha):
        # y: (ns, 3), sites: (ns, 3) -> matrix (ns, ns)
        d = y[:, None, :] - sites[None, :, :]
        f = d @ A_inv_j
        d0 = d - jnp.round(f) @ A_j
        # Sum over all 27 nearest images for C^infty smoothness everywhere
        disp = d0[:, :, None, :] + shifts_j[None, None, :, :]
        r2 = jnp.sum(disp ** 2, axis=-1)
        return jnp.sum(jnp.exp(-alpha * r2), axis=-1)

    def single(params, x):
        r = x.reshape(n, 3)
        d_raw = r[:, None, :] - r[None, :, :]
        d = ws_min_image(d_raw)
        r2 = jnp.sum(d ** 2, axis=-1)
        dist = jnp.sqrt(jnp.where(offdiag, r2, 1.0))
        t = dist / Lc

        # Short-range 2-body Jastrow
        cu_par = u_coeffs_t(params["u_par"], 0.25)
        cu_anti = u_coeffs_t(params["u_anti"], 0.5)
        u = jnp.where(same, poly_cut_t(t, cu_par), poly_cut_t(t, cu_anti))
        J = jnp.sum(u[iu])

        # Long-range 2-body plane-wave Jastrow (spin-resolved)
        dp = d_raw[iu]
        for s_idx, g in enumerate(G_shells):
            c_g = jnp.sum(jnp.cos(dp @ g.T), axis=-1)  # (pairs,)
            w_p = jnp.where(same_p, params["p_par"][s_idx], params["p_anti"][s_idx])
            J = J + jnp.sum(w_p * c_g)

        # 1-body crystal-field Jastrow (periodic in the 64-site bcc lattice)
        for s_idx, k_sh in enumerate(K_shells):
            J = J + params["w_cf"][s_idx] * jnp.sum(jnp.cos(r @ k_sh.T))

        # Backflow
        eta = jnp.where(same, poly_cut_t(t, params["eta_par"]), poly_cut_t(t, params["eta_anti"]))
        eta = jnp.where(offdiag, eta, 0.0)
        y = r + jnp.sum(eta[..., None] * d, axis=1)

        # Periodic Gaussian Wigner crystal orbitals
        alpha = jnp.exp(params["log_alpha"])
        sign, logabs = 1.0, J
        for ys, sites in ((y[:n_up], R_up), (y[n_up:], R_dn)):
            if ys.shape[0] == 0:
                continue
            mat = periodic_gauss_orbitals(ys, sites, alpha)
            s_det, l_det = jnp.linalg.slogdet(mat)
            sign, logabs = sign * s_det, logabs + l_det
        return sign, logabs

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn
