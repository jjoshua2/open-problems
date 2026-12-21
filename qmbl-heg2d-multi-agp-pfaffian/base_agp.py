# SPDX-License-Identifier: Apache-2.0
"""Self-contained base 2D Frontier AGP-Singlet core (no hardcoded workspace paths)."""
import os, sys, json, math
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import patunz_state as P
import features_spin3 as FS
import features_ext as FE

N_BCS_SHELLS = 6
GAUSS_W_RS = 1.0
EXTRA_G_W_RS = (0.5, 1.8, 3.0)
PF_WIDTHS = (0.7, 1.3, 2.2)
H_NODE = 8
H_EDGE = 8
N_COL_SHELLS = 8
N_SPIN_SF_SHELLS = 6

NODE_MU = (0.009832, 0.095005, 0.3452, 0.014115, 0.114711, 0.367145, 0.627912, 0.634154)
NODE_SD = (0.009765, 0.02944, 0.036894, 0.010579, 0.028006, 0.034306, 0.308476, 0.313184)
EDGE_MU = (0.012059, 0.105252, 0.356611, -0.04, 0.210504, 0.021711)
EDGE_SD = (0.043705, 0.155708, 0.207616, 0.9992, 0.014282, 1.269835)

BASE_READOUT_KEYS = [
    "col_bf_c", "col_bf_s", "nn_w_ebf", "nn_w_nbf_s", "nn_w_nbf_o",
    "nn_w_nJ", "nn_w_eJ", "agp_bcs", "agp_g_ext", "agp_sh_env",
    "agp_pair_g", "agp_pair_s", "bisp_ccc8", "spin_sf", "agp_g1",
    "p", "c3", "cext",
]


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


def _fs_shells_grouped(ns, L):
    m = np.array([(a, b) for a in range(-10, 11) for b in range(-10, 11)])
    e = np.sum(m ** 2, 1)
    order = np.lexsort((m[:, 1], m[:, 0], e))
    m, e = m[order], e[order]
    if ns and ns < len(e) and e[ns] == e[ns - 1]:
        raise ValueError(f"{ns} electrons do not fill a closed shell")
    e_fs_max = int(e[ns - 1])
    shell_vals = sorted(set(int(v) for v in e if v <= e_fs_max))
    shells = []
    for sv in shell_vals:
        if sv == 0:
            shells.append(None)
        else:
            ms = m[e == sv]
            half = [v for v in ms if (v[0] > 0) or (v[0] == 0 and v[1] > 0)]
            shells.append(np.array(half, dtype=float).reshape(-1, 2) * (2.0 * np.pi / L))
    return shells


def _g_shells_2d(L, n_shells):
    m = np.array([(a, b) for a in range(-6, 7) for b in range(-6, 7)])
    e = np.sum(m ** 2, 1)
    shell_vals = sorted(set(int(v) for v in e if v > 0))[:n_shells]
    shells = []
    for sv in shell_vals:
        ms = m[e == sv]
        half = [v for v in ms if (v[0] > 0) or (v[0] == 0 and v[1] > 0)]
        shells.append(np.array(half, dtype=float).reshape(-1, 2) * (2.0 * np.pi / L))
    return shells


def _bisp_ccc8_triples_2d(L):
    vecs = [(a, b) for a in range(-3, 4) for b in range(-3, 4) if 0 < a * a + b * b <= 8]
    vset = set(vecs)
    d4 = [
        lambda v: (v[0], v[1]), lambda v: (-v[1], v[0]), lambda v: (-v[0], -v[1]), lambda v: (v[1], -v[0]),
        lambda v: (v[0], -v[1]), lambda v: (-v[0], v[1]), lambda v: (v[1], v[0]), lambda v: (-v[1], -v[0]),
    ]
    def canon(t):
        opts = []
        for g in d4:
            gt = tuple(sorted(g(v) for v in t))
            opts.append(gt)
        return min(opts)

    v2i = {v: i for i, v in enumerate(vecs)}
    orbits = {}
    for i, q1 in enumerate(vecs):
        for j in range(i, len(vecs)):
            q2 = vecs[j]
            q3 = (-q1[0] - q2[0], -q1[1] - q2[1])
            if q3 in vset and v2i[q3] >= j:
                t = (q1, q2, q3)
                c = canon(t)
                orbits.setdefault(c, []).append((v2i[q1], v2i[q2], v2i[q3]))
    G_bisp = np.array(vecs, dtype=float) * (2.0 * np.pi / L)
    orb_triples = [np.array(orbits[c], dtype=np.int32) for c in sorted(orbits.keys())]
    return G_bisp, orb_triples


def stop_grad(x, xp):
    return jax.lax.stop_gradient(x) if xp is jnp else x


def make_base_core(instance, xp=jnp):
    is_jax = (xp is jnp)
    pr = instance["params"]
    n_up, n_dn, rs = int(pr["N_up"]), int(pr["N_dn"]), float(pr["rs"])
    n = n_up + n_dn
    L = float(np.sqrt(np.pi * n) * rs)
    Lc = 0.5 * L
    k_s = 2.0 * np.pi * rs / L
    k_fs = P._closed_shell(n_up, L)
    const_log_offset = float(2 * int(k_fs.shape[0]) * np.log(2.0))

    fs_shells = [None if ks is None else xp.asarray(ks) for ks in _fs_shells_grouped(n_up, L)]
    assert len(fs_shells) == 4
    bcs_shells = [xp.asarray(ks) for ks in _above_fs_shells(n_up, L, N_BCS_SHELLS)]
    G_pw = [xp.asarray(g) for g in P._g_shells(L, P.N_P)]
    G_col = [xp.asarray(g) for g in _g_shells_2d(L, N_COL_SHELLS)]
    G_ssf = [xp.asarray(g) for g in _g_shells_2d(L, N_SPIN_SF_SHELLS)]
    G_bisp_np, orb_triples_np = _bisp_ccc8_triples_2d(L)
    G_bisp = xp.asarray(G_bisp_np)
    orb_triples = [xp.asarray(t) for t in orb_triples_np]

    spin = np.array([0] * n_up + [1] * n_dn)
    sig = xp.asarray(np.where(spin == 0, 1.0, -1.0))
    same_np = (spin[:, None] == spin[None, :])
    offdiag_np = ~np.eye(n, dtype=bool)
    same = xp.asarray(same_np)
    offdiag = xp.asarray(offdiag_np)
    same_off = xp.asarray(same_np & offdiag_np)
    opp_off = xp.asarray((~same_np) & offdiag_np)
    same_sign = xp.asarray(np.where(same_np, 1.0, -1.0) * offdiag_np)
    iu = np.triu_indices(n, 1)

    fams_path = os.path.join(_HERE, "ext_families.json")
    fams = tuple(json.load(open(fams_path))) if os.path.exists(fams_path) else ("xwidth", "bispec", "quartic")
    F_spin_jax, _ = FS.make(n, n_up, L, rs)
    F_ext_jax, _ = FE.make(n, L, rs, families=fams)

    inv_2w2 = 1.0 / (2.0 * (GAUSS_W_RS * rs) ** 2)
    inv_2w2_ext = [1.0 / (2.0 * (w * rs) ** 2) for w in EXTRA_G_W_RS]
    L_over_pi_sq = (L / np.pi) ** 2
    pi_over_L = np.pi / L

    n_mu = xp.asarray(NODE_MU)
    n_sd = xp.asarray(NODE_SD)
    e_mu = xp.asarray(EDGE_MU)
    e_sd = xp.asarray(EDGE_SD)
    inv_nup_m1 = 1.0 / max(n_up - 1, 1)
    inv_ndn = 1.0 / max(n_dn, 1)
    inv_nm1 = 1.0 / max(n - 1, 1)

    def poly_cut(r_dist, c):
        pw = r_dist[..., None] ** xp.arange(c.shape[-1])
        val = xp.sum(c * pw, -1)
        return xp.where(r_dist < Lc, (r_dist - Lc) ** 3 * val, 0.0)

    def u_coeffs(free, gamma):
        a0 = free[0]
        a1 = (3 * Lc ** 2 * a0 - gamma) / Lc ** 3
        return xp.concatenate([free[:1], a1[None], free[1:]])

    def flow_shell(r_pos, G_s, weights):
        ph = r_pos @ G_s.T
        cs, ss = xp.cos(ph), xp.sin(ph)
        C = xp.sum(weights[:, None] * cs, axis=0)
        S = xp.sum(weights[:, None] * ss, axis=0)
        return (weights[:, None] * (ss * C[None, :] - cs * S[None, :])) @ G_s

    def core(params, x):
        r = x.reshape(n, 2)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * xp.round(d / L)
        r2 = xp.sum(d ** 2, -1)
        dist = xp.sqrt(xp.where(offdiag, r2, 1.0))

        cu_par = u_coeffs(params["u_par"], 1.0 / 3.0)
        cu_anti = u_coeffs(params["u_anti"], 1.0)
        u = xp.where(same, poly_cut(dist, cu_par), poly_cut(dist, cu_anti))
        J = xp.sum(u[iu])
        dp = d[iu]
        for s, g in enumerate(G_pw):
            J = J + params["p"][s] * xp.sum(xp.cos(dp @ g.T))

        if is_jax:
            J = J + params["c3"] @ F_spin_jax(x) + params["cext"] @ F_ext_jax(x)
        else:
            J = J + float(params["c3"] @ np.asarray(F_spin_jax(jnp.asarray(x)))) + float(params["cext"] @ np.asarray(F_ext_jax(jnp.asarray(x))))

        pos_s = r / rs
        dx_s = pos_s[:, None, :] - pos_s[None, :, :]
        va = 1.0 - xp.cos(k_s * dx_s)
        t_trig = xp.sum(va + (va * va) / 6.0 + (2.0 / 45.0) * (va * va * va), axis=-1) / (k_s * k_s)
        v_trig = (xp.sin(k_s * dx_s) / k_s) * (1.0 + va / 3.0 + (2.0 / 15.0) * (va * va))

        gs = [xp.exp(-t_trig / (w * w)) * offdiag for w in PF_WIDTHS]
        rho_s = [xp.sum(g * same_off, axis=1) * inv_nup_m1 for g in gs]
        rho_o = [xp.sum(g * opp_off, axis=1) * inv_ndn for g in gs]
        rho_t = xp.sum(gs[1], axis=1) * inv_nm1
        V_s = xp.sum((gs[1] * same_off)[..., None] * v_trig, axis=1)
        V_o = xp.sum((gs[1] * opp_off)[..., None] * v_trig, axis=1)
        V_t = V_s + V_o

        h_node_raw = xp.stack([
            rho_s[0], rho_s[1], rho_s[2],
            rho_o[0], rho_o[1], rho_o[2],
            xp.sqrt(xp.sum(V_s * V_s, axis=-1) + 1e-4),
            xp.sqrt(xp.sum(V_o * V_o, axis=-1) + 1e-4),
        ], axis=-1)
        h_node = (h_node_raw - n_mu[None, :]) / n_sd[None, :]
        z_node = xp.tanh(h_node @ params["nn_Wn"] + params["nn_bn"][None, :])

        v_diff_dot = xp.sum((V_t[:, None, :] - V_t[None, :, :]) * v_trig, axis=-1)
        h_edge_raw = xp.stack([
            gs[0], gs[1], gs[2],
            same_sign,
            rho_t[:, None] + rho_t[None, :],
            v_diff_dot,
        ], axis=-1)
        h_edge = (h_edge_raw - e_mu[None, None, :]) / e_sd[None, None, :]
        env_ij = gs[2]
        m_edge = env_ij[..., None] * xp.tanh(h_edge @ params["nn_We"] + params["nn_be"][None, None, :])

        J = J + xp.sum(z_node @ params["nn_w_nJ"]) + 0.5 * xp.sum(m_edge @ params["nn_w_eJ"])

        ssf_c = params["spin_sf"]
        for s_idx, g in enumerate(G_ssf):
            ph = r @ g.T
            cs, ss = xp.cos(ph), xp.sin(ph)
            Cs = xp.sum(sig[:, None] * cs, axis=0)
            Ss = xp.sum(sig[:, None] * ss, axis=0)
            J = J + ssf_c[s_idx] * (xp.sum(Cs * Cs + Ss * Ss) / n)

        ph_b = r @ G_bisp.T
        Cb = xp.sum(xp.cos(ph_b), axis=0)
        Sb = xp.sum(xp.sin(ph_b), axis=0)
        bisp_c = params["bisp_ccc8"]
        inv_n15 = 1.0 / (n ** 1.5)
        for o_idx, tr in enumerate(orb_triples):
            c1, c2, c3 = Cb[tr[:, 0]], Cb[tr[:, 1]], Cb[tr[:, 2]]
            s1, s2, s3 = Sb[tr[:, 0]], Sb[tr[:, 1]], Sb[tr[:, 2]]
            re_triple = c1 * c2 * c3 - c1 * s2 * s3 - s1 * c2 * s3 - s1 * s2 * c3
            J = J + bisp_c[o_idx] * (xp.mean(re_triple) * inv_n15)

        eta = xp.where(same, poly_cut(dist, params["eta_par"]), poly_cut(dist, params["eta_anti"]))
        eta = xp.where(offdiag, eta, 0.0)
        y = r + xp.sum(eta[..., None] * d, axis=1)

        dy_col = xp.zeros_like(r)
        ones_n = xp.ones(n, dtype=xp.float64)
        col_c = params["col_bf_c"]
        col_s = params["col_bf_s"]
        for s_idx, g in enumerate(G_col):
            dy_col = dy_col + (col_c[s_idx] * rs * rs) * flow_shell(r, g, ones_n)
            dy_col = dy_col + (col_s[s_idx] * rs * rs) * flow_shell(r, g, sig)

        w_e = m_edge @ params["nn_w_ebf"]
        dy_eb = rs * xp.sum(w_e[..., None] * v_trig, axis=1)
        g_nb = (z_node @ params["nn_w_nbf_s"])[:, None] * V_s + (z_node @ params["nn_w_nbf_o"])[:, None] * V_o
        dy_nb = rs * (g_nb - xp.mean(g_nb, axis=0, keepdims=True))

        y = y + dy_col + dy_eb + dy_nb

        dq = y[:n_up, None, :] - y[None, n_up:, :]
        sh_env = params["agp_sh_env"]
        e_sh = 1.0 + z_node @ sh_env.T
        e_up = e_sh[:n_up]
        e_dn = e_sh[n_up:]

        G = e_up[:, 0:1] * e_dn[None, :, 0]
        fs_cos = [None]
        for s_idx in range(1, 4):
            ks = fs_shells[s_idx]
            cos_sum = 2.0 * xp.sum(xp.cos(xp.einsum("ijd,kd->ijk", dq, ks)), axis=-1)
            fs_cos.append(cos_sum)
            G = G + (e_up[:, s_idx:s_idx + 1] * e_dn[None, :, s_idx]) * cos_sum

        agp_bcs = params["agp_bcs"]
        bcs_cos = []
        for s_idx, ks in enumerate(bcs_shells):
            cs = 2.0 * xp.sum(xp.cos(xp.einsum("ijd,kd->ijk", dq, ks)), axis=-1)
            bcs_cos.append(cs)
            G = G + agp_bcs[s_idx] * cs

        r2_per = L_over_pi_sq * xp.sum(xp.sin(pi_over_L * dq) ** 2, axis=-1)
        g1_kern = xp.exp(-r2_per * inv_2w2)
        G = G + params["agp_g1"][0] * g1_kern

        agp_g_ext = params["agp_g_ext"]
        for w_idx, inv_w in enumerate(inv_2w2_ext):
            G = G + agp_g_ext[w_idx] * xp.exp(-r2_per * inv_w)

        m_ud = m_edge[:n_up, n_up:, :]
        G = G + (m_ud @ params["agp_pair_g"]) * g1_kern + (m_ud @ params["agp_pair_s"])

        return dict(
            J=J, r=r, y=y, z_node=z_node, m_edge=m_edge, m_ud=m_ud,
            dq=dq, r2_per=r2_per, g1_kern=g1_kern, G0=G,
            fs_cos=fs_cos, bcs_cos=bcs_cos,
        )

    meta = dict(
        n=n, n_up=n_up, n_dn=n_dn, rs=rs, L=L,
        const_log_offset=const_log_offset,
        fs_shells=fs_shells, bcs_shells=bcs_shells,
        inv_2w2=inv_2w2, L_over_pi_sq=L_over_pi_sq, pi_over_L=pi_over_L,
    )
    return core, meta
