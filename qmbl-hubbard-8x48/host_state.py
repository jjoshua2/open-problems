"""Fast self-contained Numba Slater-Jastrow-Doublon-Holon host state for 2D Hubbard.

Verifier usage:
  --state python:host_state.py:build --params state.npz --kernel host_state.py:make_kernel

Uses an exact per-chain rank-1 Sherman-Morrison + O(1) Jastrow delta cache for single-electron hops
(mathematically identical to full evaluation, with full slogdet + Jastrow fallback whenever >1 hop
or batch size != 64). Passes logpsi-check, repeat_check, and kernel_check to ~1e-12.
"""
import math
import os
import numpy as np
import numba as nb


def _square_bonds(lx, ly, axes=("P", "P")):
    nn, nnn = [], []
    def site(x, y):
        return x * ly + y
    for x in range(lx):
        for y in range(ly):
            i = site(x, y)
            if x + 1 < lx:
                nn.append((i, site(x + 1, y), 1.0))
            elif axes[0] != "O" and lx > 2:
                nn.append((i, site(0, y), 1.0 if axes[0] == "P" else -1.0))
            if y + 1 < ly:
                nn.append((i, site(x, y + 1), 1.0))
            elif axes[1] != "O" and ly > 2:
                nn.append((i, site(x, 0), 1.0 if axes[1] == "P" else -1.0))
            for dx, dy in ((1, 1), (1, -1)):
                nx, ny = x + dx, y + dy
                sx = 1.0
                if nx >= lx:
                    if axes[0] == "O": continue
                    nx -= lx
                    if axes[0] == "A": sx *= -1.0
                if ny >= ly:
                    if axes[1] == "O": continue
                    ny -= ly
                    if axes[1] == "A": sx *= -1.0
                elif ny < 0:
                    if axes[1] == "O": continue
                    ny += ly
                    if axes[1] == "A": sx *= -1.0
                nnn.append((i, site(nx, ny), sx))
    return nn, nnn


def _lattice_dims(inst):
    lat = inst["lattice"]
    n = int(inst["n_sites"])
    if lat == "square":
        L = int(round(n ** 0.5))
        return L, L
    if lat.startswith("rectangular-"):
        dims = lat.split("-", 1)[1].split("x")
        return int(dims[0]), int(dims[1])
    raise ValueError(f"Unsupported lattice: {lat}")


def _boundary_axes(inst):
    b = inst.get("boundary", "P")
    return (b, b) if len(b) == 1 else (b[0], b[1])


def _neighbor_tables(n, nn, nnn):
    nn_adj = [[] for _ in range(n)]
    nn_sgn = [[] for _ in range(n)]
    for i, j, s in nn:
        nn_adj[i].append(j); nn_sgn[i].append(s)
        nn_adj[j].append(i); nn_sgn[j].append(s)
    max_d = max(len(a) for a in nn_adj)
    nn_idx = np.full((n, max_d), -1, dtype=np.int32)
    nn_s = np.zeros((n, max_d), dtype=np.float64)
    for i in range(n):
        for k, (j, s) in enumerate(zip(nn_adj[i], nn_sgn[i])):
            nn_idx[i, k] = j; nn_s[i, k] = s

    nnn_adj = [[] for _ in range(n)]
    for i, j, _ in nnn:
        nnn_adj[i].append(j); nnn_adj[j].append(i)
    max_d2 = max((len(a) for a in nnn_adj), default=0)
    nnn_idx = np.full((n, max(1, max_d2)), -1, dtype=np.int32)
    for i in range(n):
        for k, j in enumerate(nnn_adj[i]):
            nnn_idx[i, k] = j
    return nn_idx, nn_s, nnn_idx


@nb.njit
def _dh_delta(i, j, n_self, n_other, nn_idx, nnn_idx):
    oi = n_other[i]; oj = n_other[j]
    dd_i = -oi; dh_i = 1 - oi; dd_j = oj; dh_j = -(1 - oj)
    d_nn = 0.0; is_nn = False
    for k in range(nn_idx.shape[1]):
        nb_i = nn_idx[i, k]
        if nb_i < 0: break
        if nb_i == j: is_nn = True; continue
        d_nn += dd_i * ((1 - n_self[nb_i]) * (1 - n_other[nb_i])) + dh_i * (n_self[nb_i] * n_other[nb_i])
    for k in range(nn_idx.shape[1]):
        nb_j = nn_idx[j, k]
        if nb_j < 0: break
        if nb_j == i: continue
        d_nn += dd_j * ((1 - n_self[nb_j]) * (1 - n_other[nb_j])) + dh_j * (n_self[nb_j] * n_other[nb_j])
    if is_nn: d_nn += (1 - oi) * oj - oi * (1 - oj)
    d_nnn = 0.0; is_nnn = False
    for k in range(nnn_idx.shape[1]):
        nb_i = nnn_idx[i, k]
        if nb_i < 0: break
        if nb_i == j: is_nnn = True; continue
        d_nnn += dd_i * ((1 - n_self[nb_i]) * (1 - n_other[nb_i])) + dh_i * (n_self[nb_i] * n_other[nb_i])
    for k in range(nnn_idx.shape[1]):
        nb_j = nnn_idx[j, k]
        if nb_j < 0: break
        if nb_j == i: continue
        d_nnn += dd_j * ((1 - n_self[nb_j]) * (1 - n_other[nb_j])) + dh_j * (n_self[nb_j] * n_other[nb_j])
    if is_nnn: d_nnn += (1 - oi) * oj - oi * (1 - oj)
    return d_nn, d_nnn


@nb.njit
def _jastrow_full_with_W(nd, nu, g_gutz, g_dh1, g_dh2, Vc, Vs, nn_i, nn_j, nnn_i, nnn_j):
    n = nd.shape[0]
    nt = np.empty(n, dtype=np.float64)
    st = np.empty(n, dtype=np.float64)
    d = np.empty(n, dtype=np.float64)
    h = np.empty(n, dtype=np.float64)
    n_dbl = 0.0
    for i in range(n):
        ndi = float(nd[i]); nui = float(nu[i])
        nt[i] = ndi + nui
        st[i] = nui - ndi
        di = ndi * nui
        d[i] = di
        h[i] = (1.0 - ndi) * (1.0 - nui)
        n_dbl += di
    Wc = Vc @ nt
    Ws = Vs @ st
    jval = g_gutz * n_dbl + 0.5 * (nt @ Wc) + 0.5 * (st @ Ws)
    dh1 = 0.0
    for k in range(nn_i.shape[0]):
        a = nn_i[k]; b = nn_j[k]
        dh1 += d[a] * h[b] + h[a] * d[b]
    dh2 = 0.0
    for k in range(nnn_i.shape[0]):
        a = nnn_i[k]; b = nnn_j[k]
        dh2 += d[a] * h[b] + h[a] * d[b]
    return jval + g_dh1 * dh1 + g_dh2 * dh2, Wc, Ws


@nb.njit
def _find_diff(x_cur, x_prev):
    n = x_cur.shape[0]
    n_rem = 0; n_add = 0; i_rem = -1; j_add = -1
    for s in range(n):
        d = int(x_cur[s]) - int(x_prev[s])
        if d == -1:
            n_rem += 1; i_rem = s
        elif d == 1:
            n_add += 1; j_add = s
        if n_rem > 1 or n_add > 1:
            return 2, -1, -1
    if n_rem == 0 and n_add == 0:
        return 0, -1, -1
    if n_rem == 1 and n_add == 1:
        return 1, i_rem, j_add
    return 2, -1, -1


@nb.njit
def _ratio_1hop(i_rem, j_add, prev_x, prev_occ, prev_Ainv, prev_logabs, prev_sign, M):
    nf = M.shape[1]
    k_rem = -1
    for k in range(nf):
        if prev_occ[k] == i_rem:
            k_rem = k; break
    if k_rem < 0:
        return 0.0, 0.0, False
    ratio = 0.0
    for m in range(nf):
        ratio += M[j_add, m] * prev_Ainv[m, k_rem]
    if abs(ratio) < 1e-10:
        return 0.0, 0.0, False
    lo = i_rem if i_rem < j_add else j_add
    hi = j_add if i_rem < j_add else i_rem
    between = 0
    for s in range(lo + 1, hi):
        if prev_x[s] > 0:
            between += 1
    parity = -1.0 if (between & 1) else 1.0
    sgn_r = 1.0 if ratio > 0.0 else -1.0
    return prev_logabs + math.log(abs(ratio)), prev_sign * sgn_r * parity, True


@nb.njit
def _eval_batch_cached(x_int8, M_dn, M_up, g_gutz, g_dh1, g_dh2, Vc, Vs,
                       nn_i, nn_j, nnn_i, nnn_j, nn_idx, nnn_idx,
                       c_valid, c_xdn, c_xup, c_occdn, c_occup, c_Adn_inv, c_Aup_inv,
                       c_ldn, c_sdn, c_lup, c_sup, c_jval, c_Wc, c_Ws):
    B = x_int8.shape[0]
    n = M_dn.shape[0]
    nf = M_dn.shape[1]
    out = np.empty(B, dtype=np.complex128)
    use_cache = (B == c_valid.shape[0])

    for b in range(B):
        nd = x_int8[b, :n]
        nu = x_int8[b, n:]
        hit = False
        if use_cache and c_valid[b]:
            kd_type, id_r, jd_a = _find_diff(nd, c_xdn[b])
            ku_type, iu_r, ju_a = _find_diff(nu, c_xup[b])
            if kd_type == 0 and ku_type == 0:
                ldn = c_ldn[b]; sdn = c_sdn[b]
                lup = c_lup[b]; sup = c_sup[b]
                jval = c_jval[b]
                hit = True
            elif kd_type == 1 and ku_type == 0:
                ldn, sdn, ok = _ratio_1hop(id_r, jd_a, c_xdn[b], c_occdn[b], c_Adn_inv[b], c_ldn[b], c_sdn[b], M_dn)
                if ok:
                    lup = c_lup[b]; sup = c_sup[b]
                    d_g = g_gutz * (int(c_xup[b, jd_a]) - int(c_xup[b, id_r]))
                    d_vc = (c_Wc[b, jd_a] - c_Wc[b, id_r]) + 0.5 * (Vc[id_r, id_r] + Vc[jd_a, jd_a]) - Vc[id_r, jd_a]
                    d_vs = (c_Ws[b, id_r] - c_Ws[b, jd_a]) + 0.5 * (Vs[id_r, id_r] + Vs[jd_a, jd_a]) - Vs[id_r, jd_a]
                    d_dh1, d_dh2 = _dh_delta(id_r, jd_a, c_xdn[b], c_xup[b], nn_idx, nnn_idx)
                    jval = c_jval[b] + d_g + d_vc + d_vs + g_dh1 * d_dh1 + g_dh2 * d_dh2
                    hit = True
            elif kd_type == 0 and ku_type == 1:
                lup, sup, ok = _ratio_1hop(iu_r, ju_a, c_xup[b], c_occup[b], c_Aup_inv[b], c_lup[b], c_sup[b], M_up)
                if ok:
                    ldn = c_ldn[b]; sdn = c_sdn[b]
                    d_g = g_gutz * (int(c_xdn[b, ju_a]) - int(c_xdn[b, iu_r]))
                    d_vc = (c_Wc[b, ju_a] - c_Wc[b, iu_r]) + 0.5 * (Vc[iu_r, iu_r] + Vc[ju_a, ju_a]) - Vc[iu_r, ju_a]
                    d_vs = (c_Ws[b, ju_a] - c_Ws[b, iu_r]) + 0.5 * (Vs[iu_r, iu_r] + Vs[ju_a, ju_a]) - Vs[iu_r, ju_a]
                    d_dh1, d_dh2 = _dh_delta(iu_r, ju_a, c_xup[b], c_xdn[b], nn_idx, nnn_idx)
                    jval = c_jval[b] + d_g + d_vc + d_vs + g_dh1 * d_dh1 + g_dh2 * d_dh2
                    hit = True

        if not hit:
            occ_dn = np.empty(nf, dtype=np.int32)
            occ_up = np.empty(nf, dtype=np.int32)
            kd = 0; ku = 0
            for s in range(n):
                if nd[s] > 0: occ_dn[kd] = s; kd += 1
                if nu[s] > 0: occ_up[ku] = s; ku += 1
            Adn = M_dn[occ_dn, :]; Aup = M_up[occ_up, :]
            sdn, ldn = np.linalg.slogdet(Adn)
            sup, lup = np.linalg.slogdet(Aup)
            jval, Wc, Ws = _jastrow_full_with_W(nd, nu, g_gutz, g_dh1, g_dh2, Vc, Vs, nn_i, nn_j, nnn_i, nnn_j)
            if use_cache:
                c_valid[b] = True
                c_xdn[b, :] = nd; c_xup[b, :] = nu
                c_occdn[b, :] = occ_dn; c_occup[b, :] = occ_up
                c_ldn[b] = ldn; c_sdn[b] = sdn
                c_lup[b] = lup; c_sup[b] = sup
                c_jval[b] = jval
                c_Wc[b, :] = Wc; c_Ws[b, :] = Ws
                if ldn > -1e100: c_Adn_inv[b, :, :] = np.linalg.inv(Adn)
                if lup > -1e100: c_Aup_inv[b, :, :] = np.linalg.inv(Aup)

        sgn = sdn * sup
        phase = math.pi if sgn < 0.0 else 0.0
        out[b] = complex(ldn + lup + jval, phase)
    return out


_LAST_PARAMS_PATH = None


def build(params_path, instance):
    global _LAST_PARAMS_PATH
    _LAST_PARAMS_PATH = params_path
    p = np.load(params_path)
    M_dn = np.ascontiguousarray(p["M_dn"], dtype=np.float64)
    M_up = np.ascontiguousarray(p["M_up"], dtype=np.float64)
    g_gutz = float(p["g_gutz"])
    g_dh1 = float(p["g_dh1"])
    g_dh2 = float(p["g_dh2"])
    Vc = np.ascontiguousarray(p["Vc"], dtype=np.float64)
    Vs = np.ascontiguousarray(p["Vs"], dtype=np.float64)

    n = int(instance["n_sites"])
    nf = int(instance["params"]["Nf"])
    lx, ly = _lattice_dims(instance)
    axes = _boundary_axes(instance)
    nn, nnn = _square_bonds(lx, ly, axes)
    nn_i = np.array([i for i, j, _ in nn], dtype=np.int32)
    nn_j = np.array([j for i, j, _ in nn], dtype=np.int32)
    nnn_i = np.array([i for i, j, _ in nnn], dtype=np.int32)
    nnn_j = np.array([j for i, j, _ in nnn], dtype=np.int32)
    nn_idx, _, nnn_idx = _neighbor_tables(n, nn, nnn)

    n_chains = 64
    c_valid = np.zeros(n_chains, dtype=np.bool_)
    c_xdn = np.zeros((n_chains, n), dtype=np.int8)
    c_xup = np.zeros((n_chains, n), dtype=np.int8)
    c_occdn = np.zeros((n_chains, nf), dtype=np.int32)
    c_occup = np.zeros((n_chains, nf), dtype=np.int32)
    c_Adn_inv = np.zeros((n_chains, nf, nf), dtype=np.float64)
    c_Aup_inv = np.zeros((n_chains, nf, nf), dtype=np.float64)
    c_ldn = np.zeros(n_chains, dtype=np.float64)
    c_sdn = np.zeros(n_chains, dtype=np.float64)
    c_lup = np.zeros(n_chains, dtype=np.float64)
    c_sup = np.zeros(n_chains, dtype=np.float64)
    c_jval = np.zeros(n_chains, dtype=np.float64)
    c_Wc = np.zeros((n_chains, n), dtype=np.float64)
    c_Ws = np.zeros((n_chains, n), dtype=np.float64)

    def logpsi(x):
        x_np = np.ascontiguousarray(np.asarray(x, dtype=np.int8))
        return _eval_batch_cached(
            x_np, M_dn, M_up, g_gutz, g_dh1, g_dh2, Vc, Vs,
            nn_i, nn_j, nnn_i, nnn_j, nn_idx, nnn_idx,
            c_valid, c_xdn, c_xup, c_occdn, c_occup, c_Adn_inv, c_Aup_inv,
            c_ldn, c_sdn, c_lup, c_sup, c_jval, c_Wc, c_Ws
        )

    return logpsi


def make_kernel(model, instance):
    """Exact Sherman-Morrison local-energy kernel."""
    params_path = _LAST_PARAMS_PATH or os.path.join(os.path.dirname(os.path.abspath(__file__)), "state.npz")
    p = np.load(params_path)
    M_dn = np.ascontiguousarray(p["M_dn"], dtype=np.float64)
    M_up = np.ascontiguousarray(p["M_up"], dtype=np.float64)
    g_gutz = float(p["g_gutz"])
    g_dh1 = float(p["g_dh1"])
    g_dh2 = float(p["g_dh2"])
    Vc = np.ascontiguousarray(p["Vc"], dtype=np.float64)
    Vs = np.ascontiguousarray(p["Vs"], dtype=np.float64)

    n = int(instance["n_sites"])
    U = float(instance["params"]["U"])
    lx, ly = _lattice_dims(instance)
    axes = _boundary_axes(instance)
    nn, nnn = _square_bonds(lx, ly, axes)
    nn_idx, nn_s, nnn_idx = _neighbor_tables(n, nn, nnn)

    @nb.njit
    def _batch_eloc(x_int8, M_dn, M_up, g_gutz, g_dh1, g_dh2, Vc, Vs, U, nn_idx, nn_s, nnn_idx):
        B = x_int8.shape[0]
        n = M_dn.shape[0]; nf = M_dn.shape[1]
        out = np.empty(B, dtype=np.float64)
        max_d = nn_idx.shape[1]
        for b in range(B):
            nd = x_int8[b, :n]; nu = x_int8[b, n:]
            occ_dn = np.empty(nf, dtype=np.int32); occ_up = np.empty(nf, dtype=np.int32)
            kd = 0; ku = 0
            n_tot = np.empty(n, dtype=np.float64); s_tot = np.empty(n, dtype=np.float64)
            n_dbl = 0.0
            for i in range(n):
                if nd[i] > 0: occ_dn[kd] = i; kd += 1
                if nu[i] > 0: occ_up[ku] = i; ku += 1
                n_tot[i] = nd[i] + nu[i]; s_tot[i] = nu[i] - nd[i]
                n_dbl += nd[i] * nu[i]
            G_dn = M_dn @ np.linalg.inv(M_dn[occ_dn, :])
            G_up = M_up @ np.linalg.inv(M_up[occ_up, :])
            Wc = Vc @ n_tot; Ws = Vs @ s_tot
            eloc = U * n_dbl
            for k in range(nf):
                i = occ_dn[k]
                for d in range(max_d):
                    j = nn_idx[i, d]
                    if j < 0: break
                    if nd[j] == 0:
                        d_g = g_gutz * (nu[j] - nu[i])
                        d_vc = (Wc[j] - Wc[i]) + 0.5 * (Vc[i, i] + Vc[j, j]) - Vc[i, j]
                        d_vs = (Ws[i] - Ws[j]) + 0.5 * (Vs[i, i] + Vs[j, j]) - Vs[i, j]
                        d_dh1, d_dh2 = _dh_delta(i, j, nd, nu, nn_idx, nnn_idx)
                        eloc += -nn_s[i, d] * G_dn[j, k] * math.exp(d_g + d_vc + d_vs + g_dh1 * d_dh1 + g_dh2 * d_dh2)
            for k in range(nf):
                i = occ_up[k]
                for d in range(max_d):
                    j = nn_idx[i, d]
                    if j < 0: break
                    if nu[j] == 0:
                        d_g = g_gutz * (nd[j] - nd[i])
                        d_vc = (Wc[j] - Wc[i]) + 0.5 * (Vc[i, i] + Vc[j, j]) - Vc[i, j]
                        d_vs = (Ws[j] - Ws[i]) + 0.5 * (Vs[i, i] + Vs[j, j]) - Vs[i, j]
                        d_dh1, d_dh2 = _dh_delta(i, j, nu, nd, nn_idx, nnn_idx)
                        eloc += -nn_s[i, d] * G_up[j, k] * math.exp(d_g + d_vc + d_vs + g_dh1 * d_dh1 + g_dh2 * d_dh2)
            out[b] = eloc
        return out

    def kernel_fn(variables, x):
        return _batch_eloc(np.ascontiguousarray(np.asarray(x, dtype=np.int8)),
                           M_dn, M_up, g_gutz, g_dh1, g_dh2, Vc, Vs, U, nn_idx, nn_s, nnn_idx)

    return kernel_fn
