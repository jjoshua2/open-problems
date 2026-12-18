# Apache-2.0. patunz SJB (github.com/patunz/qmbl-heg2d @ 7ea9812) with exact Slater-limit
# AGP / BCS singlet-pairing determinant (commensurate C4v BCS k-shells + C^infty periodic
# real-space Gaussian pairing kernel) times spin-resolved 3-body and extension Jastrow.
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import patunz_state as P, features_spin3 as FS, features_ext as FE

N_BCS_SHELLS = 6
GAUSS_W_RS = 1.0  # in units of rs


def _above_fs_shells(ns, L, n_shells=N_BCS_SHELLS):
    m = np.array([(a, b) for a in range(-10, 11) for b in range(-10, 11)])
    e = np.sum(m ** 2, 1)
    order = np.lexsort((m[:, 1], m[:, 0], e))
    m, e = m[order], e[order]
    if ns and ns < len(e) and e[ns] == e[ns - 1]:
        raise ValueError(f"{ns} electrons do not fill a closed shell")
    e_fs_max = int(e[ns - 1])
    shell_vals = sorted(set(int(v) for v in e if v > e_fs_max))[:n_shells]
    shells = []
    for sv in shell_vals:
        ms = m[e == sv]
        half = [v for v in ms if (v[0] > 0) or (v[0] == 0 and v[1] > 0)]
        shells.append(np.array(half, dtype=float).reshape(-1, 2) * (2.0 * np.pi / L))
    return shells


def build(instance):
    n_up, n_dn, L = P.geometry(instance)
    if n_up != n_dn or n_up == 0:
        raise ValueError("AGP singlet-pairing state requires unpolarized N_up == N_dn > 0")
    n = n_up + n_dn
    rs = float(instance["params"]["rs"])
    Lc = L / 2.0
    k_fs = jnp.asarray(P._closed_shell(n_up, L))
    const_log_offset = float(2 * int(k_fs.shape[0]) * np.log(2.0))
    bcs_shells = [jnp.asarray(ks) for ks in _above_fs_shells(n_up, L, N_BCS_SHELLS)]
    G_pw = [jnp.asarray(g) for g in P._g_shells(L, P.N_P)]
    spin = np.array([0] * n_up + [1] * n_dn)
    same = jnp.asarray(spin[:, None] == spin[None, :])
    offdiag = jnp.asarray(~np.eye(n, dtype=bool))
    iu = np.triu_indices(n, 1)

    fams_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ext_families.json")
    fams = tuple(json.load(open(fams_path))) if os.path.exists(fams_path) else ("xwidth", "bispec", "quartic")
    F_spin, _ = FS.make(n, n_up, L, rs)
    F_ext, _ = FE.make(n, L, rs, families=fams)
    w_bohr = GAUSS_W_RS * rs
    inv_2w2 = 1.0 / (2.0 * w_bohr * w_bohr)
    L_over_pi_sq = (L / np.pi) ** 2
    pi_over_L = np.pi / L

    def poly_cut(r, c):
        pw = r[..., None] ** jnp.arange(c.shape[-1])
        val = jnp.sum(c * pw, -1)
        return jnp.where(r < Lc, (r - Lc) ** 3 * val, 0.0)

    def u_coeffs(free, gamma):
        a0 = free[0]
        a1 = (3 * Lc ** 2 * a0 - gamma) / Lc ** 3
        return jnp.concatenate([free[:1], a1[None], free[1:]])

    def single(params, x):
        r = x.reshape(n, 2)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d ** 2, -1)
        dist = jnp.sqrt(jnp.where(offdiag, r2, 1.0))

        cu_par = u_coeffs(params["u_par"], 1.0 / 3.0)
        cu_anti = u_coeffs(params["u_anti"], 1.0)
        u = jnp.where(same, poly_cut(dist, cu_par), poly_cut(dist, cu_anti))
        J = jnp.sum(u[iu])
        dp = d[iu]
        for s, g in enumerate(G_pw):
            J = J + params["p"][s] * jnp.sum(jnp.cos(dp @ g.T))
        J = J + params["c3"] @ F_spin(x) + params["cext"] @ F_ext(x)

        eta = jnp.where(same, poly_cut(dist, params["eta_par"]), poly_cut(dist, params["eta_anti"]))
        eta = jnp.where(offdiag, eta, 0.0)
        y = r + jnp.sum(eta[..., None] * d, axis=1)

        dq = y[:n_up, None, :] - y[None, n_up:, :]
        G = 1.0 + 2.0 * jnp.sum(jnp.cos(jnp.einsum("ijd,kd->ijk", dq, k_fs)), axis=-1)
        agp_bcs = params["agp_bcs"]
        for s_idx, ks in enumerate(bcs_shells):
            G = G + agp_bcs[s_idx] * (2.0 * jnp.sum(jnp.cos(jnp.einsum("ijd,kd->ijk", dq, ks)), axis=-1))
        # C^infty strictly periodic chord distance squared on torus: no minimum-image discontinuity
        r2_per = L_over_pi_sq * jnp.sum(jnp.sin(pi_over_L * dq) ** 2, axis=-1)
        G = G + params["agp_g1"][0] * jnp.exp(-r2_per * inv_2w2)

        s, l = jnp.linalg.slogdet(G)
        return s, J + l - const_log_offset

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn
