import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import base64
import gc
import json
import lzma
import math
from fractions import Fraction
from itertools import combinations
import numpy as np

# IEEE-754 binary64 constants
U_EPS = 2.0 ** -53
ETA_SUB = 2.0 ** -1074
F0, F1, FH = Fraction(0), Fraction(1), Fraction(1, 2)

H_FIELD_NUM = 9
H_FIELD_DEN = 20
TH_DEN = 1000000
TH_INTS = [
    -16177, 90278, -67930, 77184, 86354, 103378, 73612, -3509, 40026, -101928,
    -232172, 112936, 51655, 36815, 16239, -83975, 0, 10013, 10013, 90590,
    50355, 63328, -23667, 0, 50355, -23667, -158022, 46433, -25625, -16195,
    23647, -29425, 2711, 45661, 46174, 86703, -11512, -188202, -36150, 134382,
    -189137, 22829, -41225, 97981, -49951, -119893, 1796, -5548, 38737, 52225,
    12615, -5073, 14773, -6360, -47162, -44699, -39323, 16048, 16048, -93370,
    -244265, 507543, -128278, 259140, 382899, -64169, -6038, -2000, -27410, -4316,
    122403, 14760, -55365, 15843, -128491, 184003, 363737, -67037, -131, -2433,
    -75286, 11101, 249388, 38834, -93900, 16764
]

def frob_upper(A):
    A = np.asarray(A, dtype=np.float64)
    assert np.all(np.isfinite(A))
    n = A.size
    if A.ndim == 2:
        s = float(np.einsum("ij,ij->", A, A))
    else:
        s = float(np.dot(A.ravel(), A.ravel()))
    assert (n + 1) * U_EPS < 0.01
    gamma_n = ((n + 1) * U_EPS) / (1.0 - (n + 1) * U_EPS)
    s_hi = ((s + (n + 4) * ETA_SUB) / (1.0 - gamma_n)) * (1.0 + 1e-11)
    return math.sqrt(s_hi) * (1.0 + 4.0 * U_EPS)


def matmul_with_frob_err(A, B):
    m, k = A.shape
    k2, n = B.shape
    assert k == k2 and k <= 65536
    C = A @ B
    assert np.all(np.isfinite(C)) and max(abs(float(C.min())), abs(float(C.max()))) < 1e100
    gamma_k = (k * U_EPS) / (1.0 - k * U_EPS)
    err_f = (1.0 + 1e-9) * gamma_k * frob_upper(A) * frob_upper(B) + (k * math.sqrt(m * n) + 1.0) * ETA_SUB
    return C, err_f


D4_MATS = [
    ( 1, 0, 0, 1), (-1, 0, 0, 1), ( 0,-1, 1, 0), ( 0,-1,-1, 0),
    (-1, 0, 0,-1), ( 1, 0, 0,-1), ( 0, 1,-1, 0), ( 0, 1, 1, 0),
]


def build_4x4_motif_terms():
    N = 16
    sites = [(x, y) for x in range(4) for y in range(4)]
    smap = {p: i for i, p in enumerate(sites)}
    stag = [1 if (x + y) % 2 == 0 else -1 for x, y in sites]
    perms = []
    for a, b, c, d in D4_MATS:
        p = [smap[(int(round(a*(x-1.5)+b*(y-1.5)+1.5)), int(round(c*(x-1.5)+d*(y-1.5)+1.5)))] for x, y in sites]
        if p not in perms:
            perms.append(p)
    assert len(perms) == 8

    def orbit_key_edges(edge_list, tag, anchor_site=None):
        best = None
        for a, b, c, d in D4_MATS:
            pts, te = [], []
            for u, v in edge_list:
                x1, y1 = sites[u]; x2, y2 = sites[v]
                p1 = (a*x1 + b*y1, c*x1 + d*y1); p2 = (a*x2 + b*y2, c*x2 + d*y2)
                pts.append(p1); pts.append(p2); te.append((p1, p2) if p1 < p2 else (p2, p1))
            ap = None
            if anchor_site is not None:
                ax, ay = sites[anchor_site]; ap = (a*ax + b*ay, c*ax + d*ay); pts.append(ap)
            tx, ty = min(pts)
            se = tuple(sorted(((p[0]-tx, p[1]-ty), (q[0]-tx, q[1]-ty)) for p, q in te))
            sa = (ap[0]-tx, ap[1]-ty) if ap is not None else None
            cand = (tag, sa, se)
            if best is None or cand < best:
                best = cand
        return best

    def sym_cls_edges(elist, anchor=None):
        return min((p[anchor] if anchor is not None else None,
                    tuple(sorted((min(p[u], p[v]), max(p[u], p[v])) for u, v in elist))) for p in perms)

    def d2(u, v):
        return (sites[u][0] - sites[v][0])**2 + (sites[u][1] - sites[v][1])**2

    nn_edges = [(u, v) for u in range(N) for v in range(u + 1, N) if d2(u, v) == 1]
    assert len(nn_edges) == 24

    by_orbit_def = {}
    s_cls = {}
    for u in range(N):
        s_cls.setdefault(min(p[u] for p in perms), []).append(u)
    for sc, ulist in sorted(s_cls.items()):
        by_orbit_def.setdefault(("F",), []).append(("F", ulist))

    sym2 = {}
    for u in range(N):
        for v in range(u + 1, N):
            sym2.setdefault(sym_cls_edges([(u, v)]), set()).add((u, v))
    for sc, eset in sorted(sym2.items()):
        elist = sorted(eset)
        by_orbit_def.setdefault(orbit_key_edges([elist[0]], "ZZ"), []).append(("ZZ", elist))
        by_orbit_def.setdefault(orbit_key_edges([elist[0]], "XY"), []).append(("XY", elist))

    sym3 = {}
    for u, v in nn_edges:
        for w in range(N):
            if w == u or w == v:
                continue
            if min(d2(w, u), d2(w, v)) <= 2:
                sym3.setdefault(sym_cls_edges([(u, v)], w), set()).add((w, (u, v)))
    for sc, tset in sorted(sym3.items()):
        tlist = sorted(tset); w0, e0 = tlist[0]
        by_orbit_def.setdefault(orbit_key_edges([e0], "3ZZ", w0), []).append(("3ZZ", tlist))
        by_orbit_def.setdefault(orbit_key_edges([e0], "3XY", w0), []).append(("3XY", tlist))

    sym4 = {}
    for i, e1 in enumerate(nn_edges):
        for j in range(i + 1, len(nn_edges)):
            e2 = nn_edges[j]
            if e1[0] in e2 or e1[1] in e2:
                continue
            if min(d2(a, b) for a in e1 for b in e2) <= 2:
                sym4.setdefault(sym_cls_edges([e1, e2]), set()).add(tuple(sorted([e1, e2])))
    for sc, qset in sorted(sym4.items()):
        qlist = sorted(qset)
        by_orbit_def.setdefault(orbit_key_edges(list(qlist[0]), "4SS"), []).append(("4SS", qlist))
        by_orbit_def.setdefault(orbit_key_edges(list(qlist[0]), "4ZZ"), []).append(("4ZZ", qlist))

    zs_defs = []
    for ok in sorted(by_orbit_def.keys()):
        lst = by_orbit_def[ok]
        if len(lst) < 2:
            continue
        for d_i in lst[1:]:
            zs_defs.append((d_i, lst[0]))
    assert len(zs_defs) == len(TH_INTS)

    h_frac = Fraction(H_FIELD_NUM, H_FIELD_DEN)
    motif_coeff = {}
    def add_group(d_item, coef):
        kind, items = d_item
        w = coef / Fraction(len(items))
        for it in items:
            key = (kind, it)
            motif_coeff[key] = motif_coeff.get(key, F0) + w

    add_group(("ZZ", nn_edges), Fraction(2))
    add_group(("XY", nn_edges), Fraction(2))
    add_group(("F", list(range(N))), h_frac)
    for k_idx, (da, db) in enumerate(zs_defs):
        th = Fraction(TH_INTS[k_idx], TH_DEN)
        if th != 0:
            add_group(da, th)
            add_group(db, -th)

    # EXACT FRACTION AUDIT 1: Infinite-lattice Z^2 x D4 orbit sums!
    orbit_sums = {}
    for (kind, it), c in motif_coeff.items():
        if c == 0:
            continue
        if kind == "F":
            ok = ("F",)
        elif kind in ("ZZ", "XY"):
            ok = orbit_key_edges([it], kind)
        elif kind in ("3ZZ", "3XY"):
            ok = orbit_key_edges([it[1]], kind, it[0])
        elif kind in ("4SS", "4ZZ"):
            ok = orbit_key_edges(list(it), kind)
        else:
            raise ValueError(kind)
        orbit_sums[ok] = orbit_sums.get(ok, F0) + c

    nn_zz_ok = orbit_key_edges([nn_edges[0]], "ZZ")
    nn_xy_ok = orbit_key_edges([nn_edges[0]], "XY")
    for ok, val in orbit_sums.items():
        if ok == nn_zz_ok or ok == nn_xy_ok:
            assert val == Fraction(2), f"NN orbit {ok} sum={val} != 2"
        elif ok == ("F",):
            assert val == h_frac, f"Field orbit sum={val} != {h_frac}"
        else:
            assert val == F0, f"Non-zero residual on orbit {ok}: {val}"
    assert orbit_sums[nn_zz_ok] == Fraction(2) and orbit_sums[nn_xy_ok] == Fraction(2) and orbit_sums[("F",)] == h_frac

    # EXACT FRACTION AUDIT 2: Exact D4 invariance of motif_coeff!
    for p in perms:
        for (kind, it), c in motif_coeff.items():
            if kind == "F":
                it2 = p[it]
            elif kind in ("ZZ", "XY"):
                it2 = (min(p[it[0]], p[it[1]]), max(p[it[0]], p[it[1]]))
            elif kind in ("3ZZ", "3XY"):
                w, (u, v) = it
                it2 = (p[w], (min(p[u], p[v]), max(p[u], p[v])))
            elif kind in ("4SS", "4ZZ"):
                (a, b), (cc, dd) = it
                e1 = (min(p[a], p[b]), max(p[a], p[b]))
                e2 = (min(p[cc], p[dd]), max(p[cc], p[dd]))
                it2 = (e1, e2) if e1 < e2 else (e2, e1)
            assert motif_coeff.get((kind, it2), F0) == c, f"D4 symmetry broken on {kind} {it}"

    terms = [(k, it, c) for (k, it), c in sorted(motif_coeff.items()) if c != 0]
    return sites, stag, terms


def build_4x4_sector_matrix_and_err(states, stag, terms):
    dim = len(states)
    diag = np.zeros(dim, dtype=np.float64)
    diag_abs = np.zeros(dim, dtype=np.float64)
    xy_terms = []
    x3_terms = []
    s4_terms = []
    tot_c_err = 0.0
    n_diag_terms = 0

    for kind, it, c_frac in terms:
        cf = float(c_frac)
        ce = float(abs(c_frac - Fraction(cf)))
        if kind == "F":
            u = it
            s = np.where((states >> u) & 1, -0.5 * stag[u], 0.5 * stag[u])
            diag += cf * s
            diag_abs += abs(cf) * 0.5
            tot_c_err += 0.5 * ce
            n_diag_terms += 1
        elif kind == "ZZ":
            u, v = it
            same = (((states >> u) & 1) == ((states >> v) & 1))
            diag += cf * np.where(same, 0.25, -0.25)
            diag_abs += abs(cf) * 0.25
            tot_c_err += 0.25 * ce
            n_diag_terms += 1
        elif kind == "3ZZ":
            w, (u, v) = it
            sw = np.where((states >> w) & 1, -0.5 * stag[w], 0.5 * stag[w])
            same = (((states >> u) & 1) == ((states >> v) & 1))
            diag += cf * (sw * np.where(same, 0.25, -0.25))
            diag_abs += abs(cf) * 0.125
            tot_c_err += 0.125 * ce
            n_diag_terms += 1
        elif kind == "4ZZ":
            (a, b), (cc, dd) = it
            s1 = np.where((((states >> a) & 1) == ((states >> b) & 1)), 0.25, -0.25)
            s2 = np.where((((states >> cc) & 1) == ((states >> dd) & 1)), 0.25, -0.25)
            diag += cf * (s1 * s2)
            diag_abs += abs(cf) * 0.0625
            tot_c_err += 0.0625 * ce
            n_diag_terms += 1
        elif kind == "XY":
            u, v = it
            xy_terms.append((u, v, cf, ce))
            tot_c_err += 0.5 * ce
        elif kind == "3XY":
            w, (u, v) = it
            x3_terms.append((w, u, v, cf, ce))
            tot_c_err += 0.25 * ce
        elif kind == "4SS":
            (a, b), (cc, dd) = it
            s1 = np.where((((states >> a) & 1) == ((states >> b) & 1)), 0.25, -0.25)
            s2 = np.where((((states >> cc) & 1) == ((states >> dd) & 1)), 0.25, -0.25)
            diag += cf * (s1 * s2)
            diag_abs += abs(cf) * 0.0625
            s4_terms.append((a, b, cc, dd, cf, ce))
            tot_c_err += 0.5625 * ce
            n_diag_terms += 1

    gamma_d = ((n_diag_terms + 2) * U_EPS) / (1.0 - (n_diag_terms + 2) * U_EPS)
    diag_err = gamma_d * float(np.max(diag_abs)) + (n_diag_terms + 2) * ETA_SUB

    elem_ops = []
    xy_by_pair = {}
    for u, v, cf, ce in xy_terms:
        xy_by_pair[(u, v)] = xy_by_pair.get((u, v), 0.0) + cf
    for (u, v), cf in sorted(xy_by_pair.items()):
        bu = (states >> u) & 1; bv = (states >> v) & 1
        di = np.nonzero(bu != bv)[0]
        if len(di) == 0:
            continue
        ci = np.searchsorted(states, states[di] ^ ((1 << u) | (1 << v)))
        elem_ops.append((di, ci, np.full(len(di), 0.5 * cf, dtype=np.float64)))

    x3_by_pair = {}
    for w, u, v, cf, ce in x3_terms:
        x3_by_pair.setdefault((u, v), []).append((w, cf))
    x3_fl_err = 0.0
    for (u, v), wlist in sorted(x3_by_pair.items()):
        bu = (states >> u) & 1; bv = (states >> v) & 1
        di = np.nonzero(bu != bv)[0]
        if len(di) == 0:
            continue
        ci = np.searchsorted(states, states[di] ^ ((1 << u) | (1 << v)))
        vals = np.zeros(len(di), dtype=np.float64)
        abs_s = 0.0
        for w, cf in wlist:
            sw = np.where((states[di] >> w) & 1, -0.5 * stag[w], 0.5 * stag[w])
            vals += (0.5 * cf) * sw
            abs_s += 0.25 * abs(cf)
        g_w = ((len(wlist) + 2) * U_EPS) / (1.0 - (len(wlist) + 2) * U_EPS)
        x3_fl_err += g_w * abs_s + (len(wlist) + 2) * ETA_SUB
        elem_ops.append((di, ci, vals))

    s4_1flip = {}
    s4_2flip = []
    for a, b, cc, dd, cf, ce in s4_terms:
        s4_1flip.setdefault((a, b), []).append((cc, dd, cf))
        s4_1flip.setdefault((cc, dd), []).append((a, b, cf))
        s4_2flip.append((a, b, cc, dd, cf))

    s4_fl_err = 0.0
    for (u, v), clist in sorted(s4_1flip.items()):
        bu = (states >> u) & 1; bv = (states >> v) & 1
        di = np.nonzero(bu != bv)[0]
        if len(di) == 0:
            continue
        ci = np.searchsorted(states, states[di] ^ ((1 << u) | (1 << v)))
        vals = np.zeros(len(di), dtype=np.float64)
        abs_s = 0.0
        for cc, dd, cf in clist:
            same = (((states[di] >> cc) & 1) == ((states[di] >> dd) & 1))
            vals += (0.5 * cf) * np.where(same, 0.25, -0.25)
            abs_s += 0.125 * abs(cf)
        g_c = ((len(clist) + 2) * U_EPS) / (1.0 - (len(clist) + 2) * U_EPS)
        s4_fl_err += g_c * abs_s + (len(clist) + 2) * ETA_SUB
        elem_ops.append((di, ci, vals))

    for a, b, cc, dd, cf in s4_2flip:
        ba = (states >> a) & 1; bb = (states >> b) & 1
        bc = (states >> cc) & 1; bd = (states >> dd) & 1
        di = np.nonzero((ba != bb) & (bc != bd))[0]
        if len(di) == 0:
            continue
        mask = (1 << a) | (1 << b) | (1 << cc) | (1 << dd)
        ci = np.searchsorted(states, states[di] ^ mask)
        elem_ops.append((di, ci, np.full(len(di), 0.25 * cf, dtype=np.float64)))

    asm_err = (1.0 + 1e-9) * (tot_c_err + diag_err + x3_fl_err + s4_fl_err) + 1e-15
    return diag, elem_ops, asm_err


def build_symmetry_blocks_sparse(states, sites, n_up):
    """
    Build sparse symmetry-irrep bases P_b and rigorously bound ||P_b^T P_b - I||_2 <= e_orth
    via exact Gershgorin bound on the block-diagonal (1x1 or 2x2 per orbit!) Gram matrix P_b^T P_b!
    """
    N = 16
    dim = len(states)
    mask_all = (1 << N) - 1
    smap = {p: i for i, p in enumerate(sites)}

    if n_up == 8:
        p_r = [smap[(3 - y, x)] for x, y in sites]
        p_f = [smap[(3 - x, y)] for x, y in sites]
        comp = lambda p, q: [p[q[i]] for i in range(N)]
        def pow_p(p, k):
            r = list(range(N))
            for _ in range(k):
                r = comp(p, r)
            return r
        elems = []
        for k in range(4):
            rk = pow_p(p_r, k)
            sf_rk = (k % 2 == 1)
            elems.append((rk, sf_rk))
            elems.append((comp(rk, p_f), not sf_rk))
        g_maps = []
        for perm, sf in elems:
            out = np.zeros(dim, dtype=np.int64)
            for i in range(N):
                out |= ((states >> i) & 1) << perm[i]
            if sf:
                out ^= mask_all
            g_maps.append(np.searchsorted(states, out))
        sectors = [
            ("n8_A1", [1, 1, 1, 1, 1, 1, 1, 1], 1),
            ("n8_A2", [1,-1, 1,-1, 1,-1, 1,-1], 1),
            ("n8_B1", [1, 1,-1,-1, 1, 1,-1,-1], 1),
            ("n8_B2", [1,-1,-1, 1, 1,-1,-1, 1], 1),
            ("n8_E+", [1, 1, 0, 0,-1,-1, 0, 0], 2),
        ]
    elif n_up >= 4:
        p_180 = [smap[(3 - x, 3 - y)] for x, y in sites]
        p_sw = [smap[(y, x)] for x, y in sites]
        p_sw2 = [p_180[p_sw[i]] for i in range(N)]
        g_maps = []
        for perm in (list(range(N)), p_180, p_sw, p_sw2):
            out = np.zeros(dim, dtype=np.int64)
            for i in range(N):
                out |= ((states >> i) & 1) << perm[i]
            g_maps.append(np.searchsorted(states, out))
        sectors = [
            (f"n{n_up}_c0", [1, 1, 1, 1], 1),
            (f"n{n_up}_c1", [1, 1,-1,-1], 1),
            (f"n{n_up}_c2", [1,-1, 1,-1], 1),
            (f"n{n_up}_c3", [1,-1,-1, 1], 1),
        ]
    else:
        return [(f"n{n_up}_full", 1, [(i, 1.0) for i in range(dim)], True, 0.0)]

    visited = np.zeros(dim, dtype=bool)
    orbits = []
    for i in range(dim):
        if visited[i]:
            continue
        orb = sorted({int(m[i]) for m in g_maps})
        for x in orb:
            visited[x] = True
        orbits.append(orb)

    blocks = []
    tot_dim = 0
    for sname, w_g, mult in sectors:
        cols_sparse = []
        max_diag_dev = 0.0
        max_off_dot = 0.0
        for orb in orbits:
            vecs = []
            reps = orb if (n_up == 8 and sname == "n8_E+") else [orb[0]]
            for rep in reps:
                acc = {}
                for m, w in zip(g_maps, w_g):
                    if w == 0:
                        continue
                    t = int(m[rep])
                    acc[t] = acc.get(t, 0.0) + w
                if sum(v * v for v in acc.values()) < 1e-12:
                    continue
                for prev in vecs:
                    dot = sum(acc.get(k, 0.0) * v for k, v in prev.items())
                    if abs(dot) > 1e-14:
                        for k, v in prev.items():
                            acc[k] = acc.get(k, 0.0) - dot * v
                acc = {k: v for k, v in acc.items() if abs(v) > 1e-12}
                n2 = sum(v * v for v in acc.values())
                if n2 > 1e-10:
                    invn = 1.0 / math.sqrt(n2)
                    vec = {k: v * invn for k, v in acc.items()}
                    vecs.append(vec)
            assert len(vecs) <= 2
            for vi in vecs:
                n2_chk = sum(v * v for v in vi.values())
                max_diag_dev = max(max_diag_dev, abs(n2_chk - 1.0))
                cols_sparse.append(sorted(vi.items()))
            if len(vecs) == 2:
                d12 = sum(vecs[0].get(k, 0.0) * v for k, v in vecs[1].items())
                max_off_dot = max(max_off_dot, abs(d12))
        if cols_sparse:
            # Exact Gershgorin bound on ||P_b^T P_b - I||_2 (each orbit block is at most 2x2 with <= 8 nonzeros!)
            e_orth = (1.0 + 1e-9) * (max_diag_dev + max_off_dot + 32.0 * U_EPS)
            assert e_orth < 1e-11, f"Orthogonality bound too large in {sname}: {e_orth}"
            blocks.append((sname, mult, cols_sparse, False, e_orth))
            tot_dim += len(cols_sparse) * mult
    assert tot_dim == dim, f"Block dim sum {tot_dim} != {dim} for n_up={n_up}"
    return blocks


def project_block_dense_and_err(dim, diag, elem_ops, cols_sparse, is_identity):
    """
    Build dense projected block M_sym = 0.5*(M + M^T) and EXACT Higham entrywise Frobenius error e_proj
    by tracking M_abs = sum |val * wa * wb| directly!
    """
    if is_identity:
        d = dim
        M = np.diag(diag.copy())
        M_abs = np.diag(np.abs(diag))
        for di, ci, vals in elem_ops:
            M[di, ci] += vals
            M_abs[di, ci] += np.abs(vals)
        M_sym = 0.5 * (M + M.T)
        n_acc = len(elem_ops) + 4
        g_acc = (n_acc * U_EPS) / (1.0 - n_acc * U_EPS)
        e_proj = (1.0 + 1e-9) * (g_acc * frob_upper(M_abs) + frob_upper(M - M_sym) + U_EPS * frob_upper(M_sym)) + d * ETA_SUB
        return M_sym, e_proj

    d = len(cols_sparse)
    state_to_cols = [[] for _ in range(dim)]
    for j, col in enumerate(cols_sparse):
        for s_idx, w in col:
            state_to_cols[s_idx].append((j, w))
    max_k = max(len(x) for x in state_to_cols)
    assert max_k <= 2

    col_arr = np.full((max_k, dim), -1, dtype=np.int32)
    w_arr = np.zeros((max_k, dim), dtype=np.float64)
    for s_idx, lst in enumerate(state_to_cols):
        for a, (j, w) in enumerate(lst):
            col_arr[a, s_idx] = j
            w_arr[a, s_idx] = w

    M = np.zeros((d, d), dtype=np.float64)
    M_abs = np.zeros((d, d), dtype=np.float64)

    for a in range(max_k):
        ca = col_arr[a]
        va = ca >= 0
        idx_a = ca[va]
        wa = w_arr[a, va]
        for b in range(max_k):
            cb = col_arr[b, va]
            vb = cb >= 0
            if not np.any(vb):
                continue
            prod = diag[va][vb] * wa[vb] * w_arr[b, va][vb]
            np.add.at(M, (idx_a[vb], cb[vb]), prod)
            np.add.at(M_abs, (idx_a[vb], cb[vb]), np.abs(prod))

    for di, ci, vals in elem_ops:
        for a in range(max_k):
            ca = col_arr[a, di]
            va = ca >= 0
            if not np.any(va):
                continue
            ca_v = ca[va]
            wa_v = w_arr[a, di[va]]
            ci_v = ci[va]
            val_v = vals[va]
            for b in range(max_k):
                cb = col_arr[b, ci_v]
                vb = cb >= 0
                if not np.any(vb):
                    continue
                prod = val_v[vb] * wa_v[vb] * w_arr[b, ci_v[vb]]
                np.add.at(M, (ca_v[vb], cb[vb]), prod)
                np.add.at(M_abs, (ca_v[vb], cb[vb]), np.abs(prod))

    frob_mabs = frob_upper(M_abs)
    del M_abs
    M_sym = M + M.T
    M_sym *= 0.5
    M -= M_sym
    frob_asym = frob_upper(M)
    del M
    # Each entry of M sums at most 8 * (len(elem_ops) + 1) products (each product has 2 muls -> +2 flops)
    n_acc = 8 * (len(elem_ops) + 1) + 4
    g_acc = (n_acc * U_EPS) / (1.0 - n_acc * U_EPS)
    e_proj = (1.0 + 1e-9) * (g_acc * frob_mabs + frob_asym + U_EPS * frob_upper(M_sym)) + d * ETA_SUB
    return M_sym, e_proj


def certify_block_min_eig_cholesky(M_sym, e_proj, asm_err, e_orth, target_lb):
    """
    Rigorous A POSTERIORI Cholesky residual Weyl lower bound on lambda_min(H|_{col(P)}):
      1. Form A = M_sym - target_lb * I (in-place to minimize RAM), factor L = cholesky(A).
      2. Since L @ L.T >= 0 mathematically for ANY real L:
           P^T H_hat P >= (target_lb - ||A - L L^T||_F - e_proj) * I.
      3. Since ||H_exact - H_hat||_2 <= asm_err and ||P^T P - I||_2 <= e_orth:
           P^T H_exact P >= (target_lb - e_res - e_proj - asm_err * (1 + e_orth)) * I =: raw_lb * I.
      4. For any nonzero y = P x in col(P), ||y||^2 = x^T P^T P x >= (1 - e_orth) ||x||^2 (and <= (1 + e_orth) ||x||^2),
         so y^T H_exact y / ||y||^2 >= raw_lb / (1 - e_orth) if raw_lb < 0 else raw_lb / (1 + e_orth)!
    """
    d = M_sym.shape[0]
    A = M_sym
    A[np.diag_indices(d)] -= target_lb
    frob_A = frob_upper(A)
    L = np.linalg.cholesky(A)
    LLT, e_llt = matmul_with_frob_err(L, L.T)
    del L
    A -= LLT
    del LLT
    e_res = frob_upper(A) + e_llt + 2.0 * U_EPS * frob_A + d * ETA_SUB
    raw_lb = target_lb - (1.0 + 1e-9) * (e_res + e_proj + asm_err * (1.0 + e_orth)) - 2.0 * ETA_SUB
    if raw_lb < 0.0:
        cert_lb = raw_lb / (1.0 - e_orth) - 8.0 * U_EPS * abs(raw_lb)
    else:
        cert_lb = raw_lb / (1.0 + e_orth) - 8.0 * U_EPS * abs(raw_lb)
    return cert_lb


def certify_e_staggered_lower_bound():
    sites, stag, terms = build_4x4_motif_terms()
    N = 16
    target_shift = -0.854925
    worst_cert_lb = 1e30

    for n_up in range(9):
        states = np.array([sum(1 << i for i in c) for c in combinations(range(N), n_up)], dtype=np.int64)
        states.sort()
        dim = len(states)
        diag, elem_ops, asm_err = build_4x4_sector_matrix_and_err(states, stag, terms)
        blocks = build_symmetry_blocks_sparse(states, sites, n_up)
        for sname, mult, cols_sparse, is_id, e_orth in blocks:
            M_sym, e_proj = project_block_dense_and_err(dim, diag, elem_ops, cols_sparse, is_id)
            lb_b = certify_block_min_eig_cholesky(M_sym, e_proj, asm_err, e_orth, target_shift)
            if lb_b < worst_cert_lb:
                worst_cert_lb = lb_b
            del M_sym

    assert worst_cert_lb > -0.8550, f"Unexpectedly loose lower bound: {worst_cert_lb}"
    return Fraction(worst_cert_lb)



from collections import defaultdict
def independent_lattice_tiling():
 sites,stag,terms=build_4x4_motif_terms()
 L=8;co=defaultdict(Fraction)
 for x in range(L):
  for y in range(L):
   def v(i):
    a,b=sites[i];return ((a+x)%L,(b+y)%L)
   def e(pair):return tuple(sorted(map(v,pair)))
   for kind,k,c in terms:
    if kind=='F': t=v(k);c*=(-1)**sum(t)
    elif kind in ('ZZ','XY'): t=e(k)
    elif kind in ('3ZZ','3XY'):
     t=(v(k[0]),e(k[1]));c*=(-1)**sum(t[0])
    else:t=tuple(sorted(map(e,k)))
    co[kind,t]+=c
 expected={}
 for x in range(L):
  for y in range(L):
   s=(x,y);expected['F',s]=Fraction(H_FIELD_NUM,H_FIELD_DEN)*(-1)**(x+y)
   for t in (((x+1)%L,y),(x,(y+1)%L)):
    edge=tuple(sorted((s,t)))
    for ty in ('ZZ','XY'):expected[ty,edge]=Fraction(1)
 assert {k:v for k,v in co.items() if v}==expected
 print('INDEPENDENT 8x8 rational all translated cluster motif operator coefficients PASS',len(co),len(expected))
independent_lattice_tiling()
