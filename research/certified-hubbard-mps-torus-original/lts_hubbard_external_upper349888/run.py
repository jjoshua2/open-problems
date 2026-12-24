#!/usr/bin/env python3
"""Certified two-sided enclosure for the 8x8 periodic Hubbard model at U/t = 8, N_up = N_dn = 28.

Hamiltonian on the 8x8 periodic square torus (64 sites, 128 nearest-neighbor bonds):
    H = -sum_{<i,j>, sigma} (c^dag_{i,sigma} c_{j,sigma} + c^dag_{j,sigma} c_{i,sigma})
        + 8 * sum_i n_{i,up} n_{i,dn},     eps_0 = E_0 / 64.

Certification architecture (100% implementation-independent, zero eigvalsh/eigh trust):
  1. Startup exact Fock-space self-tests verifying:
     (a) Jordan-Wigner Hubbard MPO vs exact Fock ED on a 4-site ring (to < 1e-13);
     (b) DQG + 2x2 cluster dual-to-primal exact algebraic identities on a 2x2 torus across
         BOTH S=0 and S=1 states in (N_up=2, N_dn=2) (to < 1e-13);
     (c) Cholesky-Weyl and Higham Frobenius rounding primitives.
  2. Certified Lower Bound (DQG + exact 2x2 plaquette operator decomposition):
     - Exact space-group (Z_8^2 x| D_4) and spin-flip (up <-> dn) averaging holds for ANY
       ground state in (N_up=28, N_dn=28) without assuming total spin S = 0.
     - Unpacks embedded low-rank factored duals Z_b^{(q)} so Y_b^{(q)} = Z_b^{(q)} (Z_b^{(q)})^T
       is PSD by mathematical construction (zero eigh trust), plus the 4-site plaquette
       operator W_C whose global Fock minimum eigenvalue across all 25 (n_up, n_dn) sectors
       is certified via Cholesky factorization + Higham GEMM residual bounds.
     - Every momentum-block residual R_ud[q], R_uu[q] (q = 0..63) is certified via Cholesky +
       Higham Weyl bounds and combined in exact fractions.Fraction arithmetic.
  3. Certified Upper Bound (2x2 Krylov-Lanczos MPS trial state in (28, 28)):
     - Constructs a U(1)_up x U(1)_dn symmetry-preserving MPS |psi_0> via fast float32 cylinder
       DMRG (chi = 96 -> 224 -> 416 -> 672 -> 1024 + 1-site polish), plus a second MPS
       |phi_wrap> approximating H_wrap |psi_0> on the 8 torus wrap bonds (chi = 448).
     - Exact float64 QR right-canonicalization of both basis states, followed by implementation-
       independent Higham Frobenius-norm certification of every 2x2 overlap and Hamiltonian
       matrix element (right-isometry norms certified via Higham GEMM ||M M^T - I||_F, zero
       eigvalsh trust), and exact Fraction evaluation of the variational Rayleigh quotient.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import base64
import json
import math
import struct
import time
import zlib
from fractions import Fraction
from itertools import combinations
import numpy as np


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


U_EPS = 2.0 ** -53
ETA_SUB = 2.0 ** -1074


def gam(n):
    check((n + 1) * U_EPS < 0.01, "Higham gamma dimension overflow")
    return ((n + 1) * U_EPS) / (1.0 - (n + 1) * U_EPS)


def frob_upper(A):
    """Rigorous IEEE-754 upper bound on exact ||A||_F using Higham's inner-product bound."""
    n = int(A.size)
    if n == 0:
        return 0.0
    s = float(np.einsum("ij,ij->", A, A)) if A.ndim == 2 else float(np.dot(A.ravel(), A.ravel()))
    gn = gam(n)
    s_hi = ((s + (n + 4) * ETA_SUB) / (1.0 - gn)) * (1.0 + 16.0 * U_EPS)
    return math.sqrt(s_hi) * (1.0 + 4.0 * U_EPS)


def certify_min_eig_cholesky(A_hat, delta_A_F=0.0):
    """Certified lower bound on lambda_min(A) for symmetric A with ||A_hat - A||_F <= delta_A_F.

    Uses eigvalsh ONLY as an untrusted hint to pick a shift lam; certification relies strictly
    on Cholesky L L^T = (A_s - lam I) + E with Higham GEMM Frobenius error bound and Weyl's
    inequality: lambda_min(A) >= lam - ||E||_F - ||A_s - A||_F.
    """
    n = A_hat.shape[0]
    As = 0.5 * (A_hat + A_hat.T)
    sym_round = U_EPS * frob_upper(As) + n * ETA_SUB
    hint = float(np.min(np.linalg.eigvalsh(As)))
    margin = max(1e-9, 1e-8 * (1.0 + abs(hint)))
    L = None
    lam = hint
    M = None
    for _ in range(12):
        lam = hint - margin
        M = As.copy()
        M[np.arange(n), np.arange(n)] -= lam
        try:
            L = np.linalg.cholesky(M)
            break
        except np.linalg.LinAlgError:
            margin *= 10.0
    check(L is not None and bool(np.all(np.isfinite(L))), "Cholesky certification failed to find valid PSD shift")
    l_fn = frob_upper(L)
    LLt = L @ L.T
    e_gemm = gam(n) * l_fn * l_fn + n * n * ETA_SUB
    diff = LLt - M
    e_diff = frob_upper(diff) * (1.0 + 2.0 * U_EPS) + n * ETA_SUB
    e_shift = 2.0 * U_EPS * frob_upper(M) + math.sqrt(n) * ETA_SUB
    tot_err = (e_gemm + e_diff + e_shift + sym_round + delta_A_F) * (1.0 + 32.0 * U_EPS)
    return Fraction.from_float(lam) - Fraction.from_float(tot_err)


def frac_floor_dec(q, digits=8):
    """Conservative decimal string <= exact Fraction q (rounded toward -infinity)."""
    scale = 10 ** digits
    n = q.numerator * scale
    d = q.denominator
    k = n // d  # exact floor division in Python!
    sign = "-" if k < 0 else ""
    ak = -k if k < 0 else k
    ip, fp = divmod(ak, scale)
    s = f"{sign}{ip}.{fp:0{digits}d}"
    check(Fraction(s) <= q, "frac_floor_dec rounding invariant violated")
    return s


def frac_ceil_dec(q, digits=8):
    """Conservative decimal string >= exact Fraction q (rounded toward +infinity)."""
    scale = 10 ** digits
    n = q.numerator * scale
    d = q.denominator
    k = -((-n) // d)  # exact ceil division!
    sign = "-" if k < 0 else ""
    ak = -k if k < 0 else k
    ip, fp = divmod(ak, scale)
    s = f"{sign}{ip}.{fp:0{digits}d}"
    check(Fraction(s) >= q, "frac_ceil_dec rounding invariant violated")
    return s


# =============================================================================
# PART 1: D4 Lattice Tables, 2x2 Cluster Operators, and Certified LB Verifier
# =============================================================================
def exact_trig_table(L):
    """Exact cos(2*pi*m/L) and sin(2*pi*m/L); for L=8 uses exact {0, +-1, +-sqrt(1/2)}."""
    if L == 8:
        s2 = math.sqrt(0.5)
        ct = [1.0, s2, 0.0, -s2, -1.0, -s2, 0.0, s2]
        st = [0.0, s2, 1.0, s2, 0.0, -s2, -1.0, -s2]
        return ct, st
    if L == 2:
        return [1.0, -1.0], [0.0, 0.0]
    ct = [math.cos(2.0 * math.pi * m / L) for m in range(L)]
    st = [math.sin(2.0 * math.pi * m / L) for m in range(L)]
    return ct, st


def make_d4_tables(L):
    M = L * L
    coords = [(kx, ky) for kx in range(L) for ky in range(L)]
    idx = {c: i for i, c in enumerate(coords)}
    add = np.zeros((M, M), dtype=np.int32)
    sub = np.zeros((M, M), dtype=np.int32)
    for a, (ax, ay) in enumerate(coords):
        for b, (bx, by) in enumerate(coords):
            add[a, b] = idx[((ax + bx) % L, (ay + by) % L)]
            sub[a, b] = idx[((ax - bx) % L, (ay - by) % L)]
    ct, _ = exact_trig_table(L)
    eps = np.array([-2.0 * (ct[kx] + ct[ky]) for kx, ky in coords], dtype=np.float64)
    d4_perms = []
    for swap in (False, True):
        for sx in (1, -1):
            for sy in (1, -1):
                p = np.zeros(M, dtype=np.int32)
                for i, (x, y) in enumerate(coords):
                    nx, ny = (y, x) if swap else (x, y)
                    p[i] = idx[((sx * nx) % L, (sy * ny) % L)]
                d4_perms.append(p)
    reps = []
    rep_map = {}
    q_to_rep = np.zeros(M, dtype=np.int32)
    q_to_perm = np.zeros((M, M), dtype=np.int32)
    for q in range(M):
        canon = min(int(p[q]) for p in d4_perms)
        if canon not in rep_map:
            rep_map[canon] = len(reps)
            reps.append(canon)
        q_to_rep[q] = rep_map[canon]
        for p in d4_perms:
            if p[q] == canon:
                q_to_perm[q] = p
                break
    return M, coords, add, sub, eps, d4_perms, np.array(reps, dtype=np.int32), q_to_rep, q_to_perm


def build_cluster_2x2(L):
    cluster_coords = [(0, 0), (1, 0), (0, 1), (1, 1)]
    K = 4
    M, k_coords, add, sub, eps, d4_perms, reps, q_to_rep, q_to_perm = make_d4_tables(L)
    sec_states = [[sum(1 << i for i in c) for c in combinations(range(K), ns)] for ns in range(K + 1)]
    sec_idx = [{s: i for i, s in enumerate(st)} for st in sec_states]
    CC = []
    for ns in range(K + 1):
        st_list = sec_states[ns]
        d = len(st_list)
        imap = sec_idx[ns]
        mat = np.zeros((K, K, d, d), dtype=np.float64)
        for i, st in enumerate(st_list):
            for b in range(K):
                if (st >> b) & 1:
                    s1 = -1.0 if (bin(st & ((1 << b) - 1)).count("1") % 2 == 1) else 1.0
                    st1 = st ^ (1 << b)
                    for a in range(K):
                        if not ((st1 >> a) & 1):
                            s2 = -1.0 if (bin(st1 & ((1 << a) - 1)).count("1") % 2 == 1) else 1.0
                            st2 = st1 | (1 << a)
                            mat[a, b, imap[st2], i] += s1 * s2
        CC.append(mat)
    uu_pairs = [(a, b) for a in range(K) for b in range(a + 1, K)]
    n_uu = len(uu_pairs)
    O2_uu = []
    for ns in range(K + 1):
        d = len(sec_states[ns])
        mat = np.zeros((n_uu, n_uu, d, d), dtype=np.float64)
        if ns >= 2:
            for p1, (a, b) in enumerate(uu_pairs):
                for p2, (c, d_) in enumerate(uu_pairs):
                    op = CC[ns][a, c] @ CC[ns][b, d_]
                    if b == c:
                        op = op - CC[ns][a, d_]
                    mat[p1, p2] = op
        O2_uu.append(mat)

    ct, st = exact_trig_table(L)
    arM = np.arange(M)
    q_m_k = sub[arM[:, None], arM[None, :]]
    # Exact integer phase index (k . r_a) mod L for every k in Z_L^2 and r_a in {(0,0),(1,0),(0,1),(1,1)}
    kr_int = np.zeros((M, K), dtype=np.int32)
    for ki, (kx, ky) in enumerate(k_coords):
        for ai, (rx, ry) in enumerate(cluster_coords):
            kr_int[ki, ai] = (kx * rx + ky * ry) % L
    ph_int = (kr_int[None, :, :, None] + kr_int[q_m_k, :][:, :, None, :]) % L
    ct_arr = np.array(ct, dtype=np.float64)
    st_arr = np.array(st, dtype=np.float64)
    U_q = ((ct_arr[ph_int] + 1j * st_arr[ph_int]) / float(M)).reshape((M, M, K * K))
    U_q_uu = U_q[:, :, [a * K + b for a, b in uu_pairs]]
    dr_int = np.zeros((M, K, K), dtype=np.int32)
    for ki, (kx, ky) in enumerate(k_coords):
        for a, (ax, ay) in enumerate(cluster_coords):
            for b, (bx, by) in enumerate(cluster_coords):
                dr_int[ki, a, b] = (kx * (ax - bx) + ky * (ay - by)) % L
    cos_kr = ct_arr[dr_int]
    return {
        "K": K, "L": L, "M": M, "sec_states": sec_states, "CC": CC,
        "uu_pairs": uu_pairs, "n_uu": n_uu, "O2_uu": O2_uu,
        "U_q": U_q, "U_q_uu": U_q_uu, "cos_kr": cos_kr,
        "d4_perms": d4_perms, "add": add, "sub": sub,
    }


def build_cluster_H_block(cl, t_mat, Vud, Vuu_p, nu, nd):
    K = cl["K"]
    du = len(cl["sec_states"][nu])
    dd = len(cl["sec_states"][nd])
    dim = du * dd
    Hu = np.einsum("ab,abij->ij", t_mat, cl["CC"][nu])
    Hd = np.einsum("ab,abij->ij", t_mat, cl["CC"][nd])
    if nu >= 2:
        Hu = Hu + np.einsum("pq,pqij->ij", Vuu_p, cl["O2_uu"][nu])
    if nd >= 2:
        Hd = Hd + np.einsum("pq,pqij->ij", Vuu_p, cl["O2_uu"][nd])
    H = np.kron(Hu, np.eye(dd)) + np.kron(np.eye(du), Hd)
    if nu >= 1 and nd >= 1:
        Vud4 = Vud.reshape((K, K, K, K))
        tmp = np.einsum("abcd,acij->bdij", Vud4, cl["CC"][nu])
        H = H + np.einsum("bdij,bdkl->ikjl", tmp, cl["CC"][nd]).reshape((dim, dim))
    return H


def certify_lb_dqg_2x2(cert_b85):
    """Rigorous Cholesky-Weyl + Higham lower bound on eps_0 = E_0 / 64 (zero eigh trust)."""
    L = 8; M = 64; N_e = 28; U = 8.0; K = 4
    M, coords, add, sub, eps, d4_perms, reps, q_to_rep, q_to_perm = make_d4_tables(L)
    nR = len(reps)
    cl = build_cluster_2x2(L)

    buf = zlib.decompress(base64.b85decode(cert_b85.encode("ascii")))
    pos = 0
    n_t = K * (K + 1) // 2
    n_ud = (K * K) * (K * K + 1) // 2
    n_uu = cl["n_uu"] * (cl["n_uu"] + 1) // 2
    n_x = n_t + n_ud + n_uu
    x_cl = np.frombuffer(buf, dtype=np.float64, count=n_x, offset=pos).copy(); pos += 8 * n_x
    alpha_r = np.frombuffer(buf, dtype=np.float64, count=nR, offset=pos).copy(); pos += 8 * nR
    beta_r = np.frombuffer(buf, dtype=np.float64, count=nR, offset=pos).copy(); pos += 8 * nR
    alpha = alpha_r[q_to_rep]
    beta = beta_r[q_to_rep]

    iu_t = np.triu_indices(K)
    iu_ud = np.triu_indices(K * K)
    iu_uu = np.triu_indices(cl["n_uu"])
    t_mat = np.zeros((K, K), dtype=np.float64)
    t_mat[iu_t] = x_cl[:n_t]; t_mat = t_mat + t_mat.T - np.diag(np.diag(t_mat))
    Vud = np.zeros((K * K, K * K), dtype=np.float64)
    Vud[iu_ud] = x_cl[n_t:n_t + n_ud]; Vud = Vud + Vud.T - np.diag(np.diag(Vud))
    V4 = Vud.reshape((K, K, K, K))
    Vud = 0.5 * (V4 + np.transpose(V4, (1, 0, 3, 2))).reshape((K * K, K * K))
    Vuu = np.zeros((cl["n_uu"], cl["n_uu"]), dtype=np.float64)
    Vuu[iu_uu] = x_cl[n_t + n_ud:]; Vuu = Vuu + Vuu.T - np.diag(np.diag(Vuu))

    # 1) Certify global minimum eigenvalue of W_C across all 25 (n_up, n_dn) Fock sectors
    t_l1 = float(np.sum(np.abs(t_mat)))
    vud_l1 = float(np.sum(np.abs(Vud)))
    vuu_l1 = float(np.sum(np.abs(Vuu)))
    e_cl_cert = None
    for nu in range(K + 1):
        for nd in range(K + 1):
            H_sec = build_cluster_H_block(cl, t_mat, Vud, Vuu, nu, nd)
            dim = H_sec.shape[0]
            e_ent = gam(20) * (2.0 * t_l1) + gam(40) * (2.0 * vuu_l1) + gam(260) * vud_l1 + 64.0 * ETA_SUB
            delta_H_F = dim * e_ent * (1.0 + 32.0 * U_EPS)
            lam_q = certify_min_eig_cholesky(H_sec, delta_A_F=delta_H_F)
            if e_cl_cert is None or lam_q < e_cl_cert:
                e_cl_cert = lam_q

    # 2) Fourier + D4 map of W_C with rigorous Higham error bounds (exact sqrt(1/2) table!)
    dc_n = 2.0 * np.einsum("ab,kab->k", t_mat, cl["cos_kr"])
    dc_Dud = M * np.einsum("qki,ij,qlj->qkl", cl["U_q"], Vud, cl["U_q"].conj()).real
    dc_Duu = (2.0 * M) * np.einsum("qki,ij,qlj->qkl", cl["U_q_uu"], Vuu, cl["U_q_uu"].conj()).real
    dc_n = sum(dc_n[p] for p in d4_perms) / 8.0
    dc_Dud = sum(dc_Dud[p[:, None, None], p[None, :, None], p[None, None, :]] for p in d4_perms) / 8.0
    dc_Duu = sum(dc_Duu[p[:, None, None], p[None, :, None], p[None, None, :]] for p in d4_perms) / 8.0
    err_dc_n = (2.0 * gam(32) * t_l1 + 64.0 * U_EPS * (1.0 + t_l1)) * 4.0
    vud_fn = frob_upper(Vud)
    vuu_fn = frob_upper(Vuu)
    err_dc_Dud_q = (M * gam(64) * vud_fn + 128.0 * M * U_EPS * vud_fn) * 4.0
    err_dc_Duu_q = (2.0 * M * gam(32) * vuu_fn + 128.0 * M * U_EPS * vuu_fn) * 4.0

    # 3) Unpack factored PSD duals Y_b^{(q)} = Z_b^{(q)} (Z_b^{(q)})^T (PSD by construction!)
    S = [np.zeros((M, M, M), dtype=np.float64) for _ in range(7)] + [np.zeros((M + 1, M + 1), dtype=np.float64)]
    err_S = [np.zeros(M, dtype=np.float64) for _ in range(7)]
    for bi in range(7):
        for ri, q in enumerate(reps):
            if bi == 5 and ri == 0:
                continue
            r = struct.unpack_from("<B", buf, pos)[0]; pos += 1
            if r > 0:
                sc = np.frombuffer(buf, dtype=np.float32, count=r, offset=pos).astype(np.float64); pos += 4 * r
                Q = np.frombuffer(buf, dtype=np.int16, count=M * r, offset=pos).reshape((M, r)).astype(np.float64); pos += 2 * M * r
                Z = (Q / 32767.0) * sc[None, :]
                z_fn = frob_upper(Z)
                Aq = Z @ Z.T
                Aq = 0.5 * (Aq + Aq.T)
                e_Y = (gam(r + 1) * z_fn * z_fn + M * r * ETA_SUB + frob_upper(Aq) * 2.0 * U_EPS) * (1.0 + 16.0 * U_EPS)
            else:
                Aq = np.zeros((M, M), dtype=np.float64)
                e_Y = 0.0
            for q2 in range(M):
                if q_to_rep[q2] == ri:
                    p = q_to_perm[q2]
                    S[bi][q2] = Aq[np.ix_(p, p)]
                    err_S[bi][q2] = e_Y
    r = struct.unpack_from("<B", buf, pos)[0]; pos += 1
    check(pos == len(buf) - (4 * r + 2 * (M + 1) * r), "Certificate buffer length mismatch")
    if r > 0:
        sc = np.frombuffer(buf, dtype=np.float32, count=r, offset=pos).astype(np.float64); pos += 4 * r
        Q = np.frombuffer(buf, dtype=np.int16, count=(M + 1) * r, offset=pos).reshape((M + 1, r)).astype(np.float64); pos += 2 * (M + 1) * r
        Z = (Q / 32767.0) * sc[None, :]
        z_fn = frob_upper(Z)
        A60 = Z @ Z.T
        A60 = 0.5 * (A60 + A60.T)
        e_Y60 = (gam(r + 1) * z_fn * z_fn + (M + 1) * r * ETA_SUB + frob_upper(A60) * 2.0 * U_EPS) * (1.0 + 16.0 * U_EPS)
    else:
        A60 = np.zeros((M + 1, M + 1), dtype=np.float64)
        e_Y60 = 0.0
    check(pos == len(buf), "Certificate trailing bytes")
    S[7] = A60
    S[5][0] = A60[1:, 1:]
    err_S[5][0] = e_Y60

    # 4) Exact DQG dual adjoint + rigorous Higham rounding bounds
    arM = np.arange(M)
    Q_grid, A_grid, C_grid = np.meshgrid(arM, arM, arM, indexing="ij")
    P_inv1 = sub[add[A_grid, C_grid], Q_grid]
    K_inv1 = sub[Q_grid, C_grid]
    K2_inv1 = sub[Q_grid, A_grid]
    P_inv2 = sub[A_grid, C_grid]
    K_inv2 = C_grid
    K2_inv2 = sub[Q_grid, A_grid]
    QMA = sub[Q_grid, A_grid]
    QMC = sub[Q_grid, C_grid]

    def sym_ud(X):
        Y = 0.5 * (X + np.swapaxes(X, 1, 2))
        return 0.5 * (Y + Y[Q_grid, QMA, QMC])

    def asym_uu(X):
        Y = 0.5 * (X + np.swapaxes(X, 1, 2))
        Y = 0.5 * (Y - Y[Q_grid, QMA, C_grid])
        return 0.5 * (Y - Y[Q_grid, A_grid, QMC])

    q_m_k = sub[arM[:, None], arM[None, :]]
    two_k = add[arM, arM]
    mask_neq_2k = np.ones((M, M), dtype=np.float64)
    mask_neq_2k[two_k, arM] = 0.0
    P2, K2 = np.meshgrid(arM, arM, indexing="ij")
    K_m_P = sub[K2, P2]

    S1, S2, S3, S4, S5, S6, S7, S6_0 = S
    d4_tr = S4[:, arM, arM] - S4[arM[:, None], arM[None, :], q_m_k]
    d4_tr_m = d4_tr * mask_neq_2k
    const_S = float(np.sum(S3[:, arM, arM]) + np.sum(d4_tr_m) + S6_0[0, 0])
    err_const = (math.sqrt(M) * float(np.sum(err_S[2]))
                 + 2.0 * math.sqrt(M) * float(np.sum(err_S[3]))
                 + e_Y60
                 + gam(2 * M * M + 4) * (float(np.sum(np.abs(S3[:, arM, arM])))
                                         + float(np.sum(np.abs(S4[:, arM, arM])))
                                         + float(np.sum(np.abs(S4[arM[:, None], arM[None, :], q_m_k])))
                                         + abs(float(S6_0[0, 0])))) * (1.0 + 32.0 * U_EPS)

    g_n = -(np.sum(S3[:, arM, arM], axis=0) + np.sum(S3[arM[:, None], q_m_k, q_m_k], axis=0))
    g_n -= (np.sum(d4_tr_m, axis=0) + np.sum(d4_tr_m[arM[:, None], q_m_k], axis=0))
    g_n += np.sum((S5 + S6 + S7)[P2, K_m_P, K_m_P], axis=0)
    g_n += 2.0 * math.sqrt(2.0) * S6_0[0, 1:]
    sum_e3 = float(np.sum(err_S[2]))
    sum_e4 = float(np.sum(err_S[3]))
    sum_e567 = float(np.sum(err_S[4]) + np.sum(err_S[5]) + np.sum(err_S[6]))
    s_l1_max = float(np.sum(np.abs(S3[:, arM, arM])) + 2.0 * np.sum(np.abs(S4[:, arM, arM]))
                     + 2.0 * np.sum(np.abs(S4[arM[:, None], arM[None, :], q_m_k]))
                     + np.sum(np.abs((S5 + S6 + S7)[P2, K_m_P, K_m_P])) + 3.0 * np.sum(np.abs(S6_0[0, 1:])))
    err_gn = (2.0 * sum_e3 + 4.0 * sum_e4 + sum_e567 + 3.0 * e_Y60 + gam(16 * M) * s_l1_max) * (1.0 + 32.0 * U_EPS)

    W_ud = sym_ud(S1 + S3 - S5[P_inv1, K_inv1, K2_inv1] + (S6 - S7)[P_inv2, K_inv2, K2_inv2])
    W_uu = asym_uu(S2 + S4 - (S6 + S7)[P_inv1, K_inv1, K2_inv1])

    c_n = 2.0 * eps - dc_n
    c_Dud = np.full((M, M, M), U / M, dtype=np.float64) - dc_Dud
    c_Duu = -dc_Duu

    r_n = (c_n - g_n) + N_e * alpha + (N_e - 1.0) * beta
    mu_mean = float(np.mean(r_n))
    d_alpha = -(r_n - mu_mean) / float(N_e)
    alpha_tot = alpha + d_alpha
    r_n_final = (c_n - g_n) + N_e * alpha_tot + (N_e - 1.0) * beta

    R_ud = c_Dud - W_ud
    R_ud[:, arM, arM] -= 0.5 * (alpha_tot[None, :] + alpha_tot[q_m_k])
    R_ud = sym_ud(R_ud)

    R_uu = c_Duu - W_uu
    db = 0.25 * (beta[None, :] + beta[q_m_k]) * mask_neq_2k
    R_uu[:, arM, arM] -= db
    R_uu[arM[:, None], arM[None, :], q_m_k] += db
    R_uu = asym_uu(R_uu)

    e_S5_tot = math.sqrt(float(np.sum(err_S[4] ** 2)))
    e_S6_tot = math.sqrt(float(np.sum(err_S[5] ** 2)))
    e_S7_tot = math.sqrt(float(np.sum(err_S[6] ** 2)))
    err_rn_tot = (err_gn + err_dc_n + 32.0 * U_EPS * (1.0 + float(np.max(np.abs(c_n)))
                  + N_e * float(np.max(np.abs(alpha_tot))) + N_e * float(np.max(np.abs(beta))))) * (1.0 + 32.0 * U_EPS)
    mu_n_lo = min(Fraction.from_float(float(v)) for v in r_n_final) - Fraction.from_float(err_rn_tot)

    lam_ud_cert = None
    lam_uu_cert = None
    for q in range(M):
        e_ud_q = (err_S[0][q] + err_S[2][q] + e_S5_tot + e_S6_tot + e_S7_tot + err_dc_Dud_q
                  + 32.0 * U_EPS * (frob_upper(R_ud[q]) + frob_upper(W_ud[q]) + frob_upper(c_Dud[q]) + M * float(np.max(np.abs(alpha_tot)))))
        lu = certify_min_eig_cholesky(R_ud[q], delta_A_F=e_ud_q)
        if lam_ud_cert is None or lu < lam_ud_cert:
            lam_ud_cert = lu

        e_uu_q = (err_S[1][q] + err_S[3][q] + e_S6_tot + e_S7_tot + err_dc_Duu_q
                  + 32.0 * U_EPS * (frob_upper(R_uu[q]) + frob_upper(W_uu[q]) + frob_upper(c_Duu[q]) + M * float(np.max(np.abs(beta)))))
        lv = certify_min_eig_cholesky(R_uu[q], delta_A_F=e_uu_q)
        if lam_uu_cert is None or lv < lam_uu_cert:
            lam_uu_cert = lv

    const_S_hi = Fraction.from_float(const_S) + Fraction.from_float(err_const)
    neg_ud = lam_ud_cert if lam_ud_cert < 0 else Fraction(0)
    neg_uu = lam_uu_cert if lam_uu_cert < 0 else Fraction(0)
    dqg_lb_rat = (-const_S_hi + N_e * mu_n_lo + (N_e * N_e) * neg_ud + (N_e * (N_e - 1)) * neg_uu) / M
    return e_cl_cert + dqg_lb_rat


# =============================================================================
# PART 2: U(1)_up x U(1)_dn DMRG + 2x2 Krylov-Lanczos Higham UB Certifier
# =============================================================================
QN_LOC = [(0, 0), (1, 0), (0, 1), (1, 1)]
OPS_SPARSE = {
    "I":    [(0, 0, 1.0), (1, 1, 1.0), (2, 2, 1.0), (3, 3, 1.0)],
    "P":    [(0, 0, 1.0), (1, 1, -1.0), (2, 2, -1.0), (3, 3, 1.0)],
    "nd":   [(3, 3, 1.0)],
    "cpuP": [(1, 0, 1.0), (3, 2, -1.0)],
    "Pcu":  [(0, 1, 1.0), (2, 3, -1.0)],
    "cpdP": [(2, 0, 1.0), (3, 1, 1.0)],
    "Pcd":  [(0, 2, 1.0), (1, 3, 1.0)],
    "cu":   [(0, 1, 1.0), (2, 3, 1.0)],
    "cpu":  [(1, 0, 1.0), (3, 2, 1.0)],
    "cd":   [(0, 2, 1.0), (1, 3, -1.0)],
    "cpd":  [(2, 0, 1.0), (3, 1, -1.0)],
}


def build_sparse_mpo(n_sites, bonds, U_val):
    adj_right = [[] for _ in range(n_sites)]
    for a, b in bonds:
        check(a < b, "bond must satisfy a < b")
        adj_right[a].append(b)
    cut_states = []
    for k in range(n_sites + 1):
        if k == 0:
            st = ["I"]
        elif k == n_sites:
            st = ["D"]
        else:
            st = ["I", "D"]
            for a in range(k):
                if adj_right[a] and max(adj_right[a]) >= k:
                    st.extend([("cpu", a), ("cu", a), ("cpd", a), ("cd", a)])
        cut_states.append(st)
    mpo = []
    for k in range(n_sites):
        Lmap = {s: idx for idx, s in enumerate(cut_states[k])}
        Rmap = {s: idx for idx, s in enumerate(cut_states[k + 1])}
        trans = []
        if "I" in Lmap and "I" in Rmap:
            trans.append((Lmap["I"], Rmap["I"], "I", 1.0))
        if "D" in Lmap and "D" in Rmap:
            trans.append((Lmap["D"], Rmap["D"], "I", 1.0))
        if "I" in Lmap and "D" in Rmap and U_val != 0.0:
            trans.append((Lmap["I"], Rmap["D"], "nd", float(U_val)))
        if adj_right[k]:
            trans.append((Lmap["I"], Rmap[("cpu", k)], "cpuP", -1.0))
            trans.append((Lmap["I"], Rmap[("cu", k)],  "Pcu",  -1.0))
            trans.append((Lmap["I"], Rmap[("cpd", k)], "cpdP", -1.0))
            trans.append((Lmap["I"], Rmap[("cd", k)],  "Pcd",  -1.0))
        for s in cut_states[k]:
            if isinstance(s, tuple):
                kind, a = s
                wL = Lmap[s]
                if k in adj_right[a]:
                    close_op = {"cpu": "cu", "cu": "cpu", "cpd": "cd", "cd": "cpd"}[kind]
                    trans.append((wL, Rmap["D"], close_op, 1.0))
                if s in Rmap:
                    trans.append((wL, Rmap[s], "P", 1.0))
        mpo.append(trans)
    return mpo


def lanczos_ground_f32(matvec, x0, n_iter=4):
    n = x0.shape[0]
    m = min(n_iter, n)
    V = np.empty((m, n), dtype=np.float32)
    alphas = np.zeros(m, dtype=np.float64)
    betas = np.zeros(max(m - 1, 0), dtype=np.float64)
    v = x0.astype(np.float32, copy=True)
    nrm = float(np.linalg.norm(v))
    if nrm < 1e-12:
        return 0.0, v
    v /= np.float32(nrm)
    V[0] = v
    k_eff = 1
    for j in range(m):
        w = matvec(V[j])
        a = float(np.dot(V[j], w))
        alphas[j] = a
        w -= np.float32(a) * V[j]
        if j > 0:
            w -= np.float32(betas[j - 1]) * V[j - 1]
        for i in range(j + 1):
            c = float(np.dot(V[i], w))
            w -= np.float32(c) * V[i]
        if j + 1 < m:
            b = float(np.linalg.norm(w))
            if b < 1e-6:
                break
            betas[j] = b
            V[j + 1] = w / np.float32(b)
            k_eff = j + 2
    T = np.diag(alphas[:k_eff])
    if k_eff > 1:
        T += np.diag(betas[:k_eff - 1], 1) + np.diag(betas[:k_eff - 1], -1)
    ev, ec = np.linalg.eigh(T)
    y = ec[:, 0].astype(np.float32) @ V[:k_eff]
    y /= np.float32(max(float(np.linalg.norm(y)), 1e-12))
    return float(ev[0]), y


def build_L_mix_f32(L_prev, B_k, A_k, trans_k):
    by_qLs_k = {}
    for (qL, s, qR), M in A_k.items(): by_qLs_k.setdefault((qL, s), []).append((qR, M))
    by_qLs_b = {}
    for (qL, s, qR), M in B_k.items(): by_qLs_b.setdefault((qL, s), []).append((qR, M))
    by_wL = {}
    for wL, wR, op, cf in trans_k:
        for so, si, v in OPS_SPARSE[op]:
            by_wL.setdefault(wL, []).append((wR, so, si, np.float32(cf * v)))
    L_next = {}
    for (qbL, qkL, wL), Lmat in L_prev.items():
        tl = by_wL.get(wL)
        if not tl: continue
        for wR, so, si, val in tl:
            kl = by_qLs_k.get((qkL, si)); bl = by_qLs_b.get((qbL, so))
            if not kl or not bl: continue
            for qkR, Ak in kl:
                tmp = Lmat @ Ak
                for qbR, Ab in bl:
                    key = (qbR, qkR, wR)
                    c = val * (Ab.T @ tmp)
                    if key in L_next: L_next[key] += c
                    else: L_next[key] = c
    return L_next


def build_R_mix_f32(R_next, B_k, A_k, trans_k):
    by_qRs_k = {}
    for (qL, s, qR), M in A_k.items(): by_qRs_k.setdefault((qR, s), []).append((qL, M))
    by_qRs_b = {}
    for (qL, s, qR), M in B_k.items(): by_qRs_b.setdefault((qR, s), []).append((qL, M))
    by_wR = {}
    for wL, wR, op, cf in trans_k:
        for so, si, v in OPS_SPARSE[op]:
            by_wR.setdefault(wR, []).append((wL, so, si, np.float32(cf * v)))
    R_prev = {}
    for (qbR, qkR, wR), Rmat in R_next.items():
        tl = by_wR.get(wR)
        if not tl: continue
        for wL, so, si, val in tl:
            kl = by_qRs_k.get((qkR, si)); bl = by_qRs_b.get((qbR, so))
            if not kl or not bl: continue
            for qkL, Ak in kl:
                tmp = Ak @ Rmat.T
                for qbL, Ab in bl:
                    key = (qbL, qkL, wL)
                    c = val * (Ab @ tmp.T)
                    if key in R_prev: R_prev[key] += c
                    else: R_prev[key] = c
    return R_prev


def optimize_2site_f32(k, L_k, R_kp1, A_k, A_kp1, trans_k, trans_kp1, chi_max, direction, n_lanczos=4):
    dL_map = {qb: M.shape[0] for (qb, qk, w), M in L_k.items() if qb == qk}
    dR_map = {qb: M.shape[0] for (qb, qk, w), M in R_kp1.items() if qb == qk}
    keys = []; offsets = []; shapes = []; tot = 0
    for qL, dL in sorted(dL_map.items()):
        for s1 in range(4):
            q1 = (qL[0] + QN_LOC[s1][0], qL[1] + QN_LOC[s1][1])
            for s2 in range(4):
                qR = (q1[0] + QN_LOC[s2][0], q1[1] + QN_LOC[s2][1])
                dR = dR_map.get(qR)
                if dR is not None:
                    keys.append((qL, s1, s2, qR)); offsets.append((tot, tot + dL * dR)); shapes.append((dL, dR)); tot += dL * dR
    key_to_idx = {ky: i for i, ky in enumerate(keys)}
    x0 = np.zeros(tot, dtype=np.float32)
    by_qM = {}
    for (qL, s1, qM), M1 in A_k.items(): by_qM.setdefault(qM, []).append((qL, s1, M1))
    for (qM, s2, qR), M2 in A_kp1.items():
        for qL, s1, M1 in by_qM.get(qM, ()):
            idx = key_to_idx.get((qL, s1, s2, qR))
            if idx is not None:
                a0, a1 = offsets[idx]; x0[a0:a1] += (M1 @ M2).ravel()
    nrm = float(np.linalg.norm(x0))
    if nrm < 1e-10:
        x0 = np.random.default_rng(1234 + k).standard_normal(tot).astype(np.float32); nrm = float(np.linalg.norm(x0))
    x0 /= np.float32(nrm)

    t1_by_wL = {}
    for wL, wM, op, cf in trans_k:
        for so, si, v in OPS_SPARSE[op]: t1_by_wL.setdefault(wL, []).append((wM, so, si, np.float32(cf * v)))
    t2_by_wM_s2i = {}
    for wM, wR, op, cf in trans_kp1:
        for so, si, v in OPS_SPARSE[op]: t2_by_wM_s2i.setdefault((wM, si), []).append((wR, so, np.float32(cf * v)))
    L_by_qk_wL = {}
    for (qbL, qkL, wL), Lmat in L_k.items():
        if wL in t1_by_wL: L_by_qk_wL.setdefault((qkL, wL), []).append((qbL, Lmat))
    R_by_qk_wR = {}
    for (qbR, qkR, wR), Rmat in R_kp1.items():
        R_by_qk_wR.setdefault((qkR, wR), []).append((qbR, np.ascontiguousarray(Rmat.T)))
    th_by_qk_s1i = {}
    for idx, (qL, s1, s2, qR) in enumerate(keys):
        th_by_qk_s1i.setdefault((qL, s1), []).append((idx, s2, qR))

    mid_to_id = {}; step1_plan = []; step2_plan = []
    for (qkL, wL), llist in L_by_qk_wL.items():
        for wM, s1o, s1i, val1 in t1_by_wL[wL]:
            tlist = th_by_qk_s1i.get((qkL, s1i))
            if not tlist: continue
            for qbL, Lmat in llist:
                Lm = Lmat if val1 == 1.0 else (val1 * Lmat)
                for idx, s2i, qkR in tlist:
                    t2 = t2_by_wM_s2i.get((wM, s2i))
                    if not t2: continue
                    mkey = (qbL, s1o, wM, s2i, qkR)
                    mid_id = mid_to_id.get(mkey)
                    if mid_id is None:
                        s2_loc = []
                        for wR, s2o, val2 in t2:
                            rlist = R_by_qk_wR.get((qkR, wR))
                            if not rlist: continue
                            for qbR, RmatT in rlist:
                                oidx = key_to_idx.get((qbL, s1o, s2o, qbR))
                                if oidx is not None:
                                    s2_loc.append((oidx, RmatT if val2 == 1.0 else (val2 * RmatT)))
                        if not s2_loc: continue
                        mid_id = len(mid_to_id); mid_to_id[mkey] = mid_id
                        for oidx, Rm in s2_loc: step2_plan.append((oidx, mid_id, Rm))
                    step1_plan.append((mid_id, Lm, idx))

    n_mid = len(mid_to_id); n_keys = len(keys)
    def matvec(x):
        views = [x[offsets[i][0]:offsets[i][1]].reshape(shapes[i]) for i in range(n_keys)]
        mids = [None] * n_mid
        for mid_id, Lm, idx in step1_plan:
            c = Lm @ views[idx]
            if mids[mid_id] is None: mids[mid_id] = c
            else: mids[mid_id] += c
        y = np.zeros(tot, dtype=np.float32)
        y_views = [y[offsets[i][0]:offsets[i][1]].reshape(shapes[i]) for i in range(n_keys)]
        for oidx, mid_id, Rm in step2_plan: y_views[oidx] += mids[mid_id] @ Rm
        return y

    e0, x_opt = lanczos_ground_f32(matvec, x0, n_iter=n_lanczos)

    blocks = {}
    for idx, (qL, s1, s2, qR) in enumerate(keys):
        qM = (qL[0] + QN_LOC[s1][0], qL[1] + QN_LOC[s1][1])
        blocks.setdefault(qM, []).append((qL, s1, s2, qR, x_opt[offsets[idx][0]:offsets[idx][1]].reshape(shapes[idx])))

    svds = {}; all_sv = []
    for qM, items in blocks.items():
        left_keys = sorted(set((qL, s1) for qL, s1, _, _, _ in items))
        right_keys = sorted(set((s2, qR) for _, _, s2, qR, _ in items))
        l_off = {}; l_tot = 0
        for qL, s1 in left_keys: d = dL_map[qL]; l_off[(qL, s1)] = (l_tot, l_tot + d); l_tot += d
        r_off = {}; r_tot = 0
        for s2, qR in right_keys: d = dR_map[qR]; r_off[(s2, qR)] = (r_tot, r_tot + d); r_tot += d
        mat = np.zeros((l_tot, r_tot), dtype=np.float32)
        for qL, s1, s2, qR, M in items:
            a0, a1 = l_off[(qL, s1)]; b0, b1 = r_off[(s2, qR)]; mat[a0:a1, b0:b1] = M
        U, S, Vt = np.linalg.svd(mat, full_matrices=False)
        svds[qM] = (U, S, Vt, left_keys, right_keys, l_off, r_off)
        for i, sv in enumerate(S): all_sv.append((float(sv), qM, i))

    all_sv.sort(key=lambda t: t[0], reverse=True)
    keep_counts = {}
    for sv, qM, _ in all_sv[:chi_max]:
        if sv > 1e-7: keep_counts[qM] = keep_counts.get(qM, 0) + 1
    if not keep_counts:
        _, qM0, _ = all_sv[0]; keep_counts[qM0] = 1
    norm2 = sum(float(np.sum(svds[qM][1][:kc].astype(np.float64) ** 2)) for qM, kc in keep_counts.items())
    inv_norm = np.float32(1.0 / math.sqrt(norm2))

    A_k_new = {}; A_kp1_new = {}
    for qM, kc in keep_counts.items():
        U, S, Vt, left_keys, right_keys, l_off, r_off = svds[qM]
        Uk = U[:, :kc]; Sk = S[:kc] * inv_norm; Vtk = Vt[:kc, :]
        if direction == "R":
            SVt = Sk[:, None] * Vtk
            for qL, s1 in left_keys: a0, a1 = l_off[(qL, s1)]; A_k_new[(qL, s1, qM)] = np.ascontiguousarray(Uk[a0:a1, :])
            for s2, qR in right_keys: b0, b1 = r_off[(s2, qR)]; A_kp1_new[(qM, s2, qR)] = np.ascontiguousarray(SVt[:, b0:b1])
        else:
            US = Uk * Sk[None, :]
            for qL, s1 in left_keys: a0, a1 = l_off[(qL, s1)]; A_k_new[(qL, s1, qM)] = np.ascontiguousarray(US[a0:a1, :])
            for s2, qR in right_keys: b0, b1 = r_off[(s2, qR)]; A_kp1_new[(qM, s2, qR)] = np.ascontiguousarray(Vtk[:, b0:b1])
    return e0, A_k_new, A_kp1_new


def optimize_1site_f32(k, L_k, R_kp1, A_k, A_next, trans_k, direction, n_lanczos=4):
    dL_map = {qb: M.shape[0] for (qb, qk, w), M in L_k.items() if qb == qk}
    dR_map = {qb: M.shape[0] for (qb, qk, w), M in R_kp1.items() if qb == qk}
    keys = []; offsets = []; shapes = []; tot = 0
    for qL, dL in sorted(dL_map.items()):
        for s in range(4):
            qR = (qL[0] + QN_LOC[s][0], qL[1] + QN_LOC[s][1])
            dR = dR_map.get(qR)
            if dR is not None:
                keys.append((qL, s, qR)); offsets.append((tot, tot + dL * dR)); shapes.append((dL, dR)); tot += dL * dR
    key_to_idx = {ky: i for i, ky in enumerate(keys)}
    x0 = np.zeros(tot, dtype=np.float32)
    for ky, M in A_k.items():
        idx = key_to_idx.get(ky)
        if idx is not None: a0, a1 = offsets[idx]; x0[a0:a1] = M.ravel()
    nrm = float(np.linalg.norm(x0))
    if nrm < 1e-10:
        x0 = np.random.default_rng(999 + k).standard_normal(tot).astype(np.float32); nrm = float(np.linalg.norm(x0))
    x0 /= np.float32(nrm)

    t_by_wL = {}
    for wL, wR, op, cf in trans_k:
        for so, si, v in OPS_SPARSE[op]: t_by_wL.setdefault(wL, []).append((wR, so, si, np.float32(cf * v)))
    L_by_qk_wL = {}
    for (qbL, qkL, wL), Lmat in L_k.items():
        if wL in t_by_wL: L_by_qk_wL.setdefault((qkL, wL), []).append((qbL, Lmat))
    R_by_qk_wR = {}
    for (qbR, qkR, wR), Rmat in R_kp1.items():
        R_by_qk_wR.setdefault((qkR, wR), []).append((qbR, np.ascontiguousarray(Rmat.T)))
    a_by_qk_si = {}
    for idx, (qL, s, qR) in enumerate(keys): a_by_qk_si.setdefault((qL, s), []).append((idx, qR))

    mid_to_id = {}; step1_plan = []; step2_plan = []
    for (qkL, wL), llist in L_by_qk_wL.items():
        for wR, so, si, val in t_by_wL[wL]:
            alist = a_by_qk_si.get((qkL, si))
            if not alist: continue
            for qbL, Lmat in llist:
                Lm = Lmat if val == 1.0 else (val * Lmat)
                for idx, qkR in alist:
                    rlist = R_by_qk_wR.get((qkR, wR))
                    if not rlist: continue
                    mkey = (qbL, so, wR, qkR)
                    mid_id = mid_to_id.get(mkey)
                    if mid_id is None:
                        s2_loc = []
                        for qbR, RmatT in rlist:
                            oidx = key_to_idx.get((qbL, so, qbR))
                            if oidx is not None: s2_loc.append((oidx, RmatT))
                        if not s2_loc: continue
                        mid_id = len(mid_to_id); mid_to_id[mkey] = mid_id
                        for oidx, Rm in s2_loc: step2_plan.append((oidx, mid_id, Rm))
                    step1_plan.append((mid_id, Lm, idx))

    n_mid = len(mid_to_id); n_keys = len(keys)
    def matvec(x):
        views = [x[offsets[i][0]:offsets[i][1]].reshape(shapes[i]) for i in range(n_keys)]
        mids = [None] * n_mid
        for mid_id, Lm, idx in step1_plan:
            c = Lm @ views[idx]
            if mids[mid_id] is None: mids[mid_id] = c
            else: mids[mid_id] += c
        y = np.zeros(tot, dtype=np.float32)
        y_views = [y[offsets[i][0]:offsets[i][1]].reshape(shapes[i]) for i in range(n_keys)]
        for oidx, mid_id, Rm in step2_plan: y_views[oidx] += mids[mid_id] @ Rm
        return y

    e0, x_opt = lanczos_ground_f32(matvec, x0, n_iter=n_lanczos)

    if direction == "R":
        by_qR = {}
        for idx, (qL, s, qR) in enumerate(keys):
            by_qR.setdefault(qR, []).append((qL, s, x_opt[offsets[idx][0]:offsets[idx][1]].reshape(shapes[idx])))
        A_k_new = {}; R_mats = {}
        for qR, items in by_qR.items():
            dR = dR_map[qR]; offs = []; r_tot = 0
            for qL, s, M in items: offs.append((r_tot, r_tot + M.shape[0])); r_tot += M.shape[0]
            mat = np.zeros((r_tot, dR), dtype=np.float32)
            for (qL, s, M), (a0, a1) in zip(items, offs): mat[a0:a1, :] = M
            Q, R = np.linalg.qr(mat, mode="reduced")
            R_mats[qR] = R
            for (qL, s, M), (a0, a1) in zip(items, offs): A_k_new[(qL, s, qR)] = np.ascontiguousarray(Q[a0:a1, :])
        A_next_new = {k2: R_mats[k2[0]] @ M2 for k2, M2 in A_next.items() if k2[0] in R_mats}
        return e0, A_k_new, A_next_new
    else:
        by_qL = {}
        for idx, (qL, s, qR) in enumerate(keys):
            by_qL.setdefault(qL, []).append((s, qR, x_opt[offsets[idx][0]:offsets[idx][1]].reshape(shapes[idx])))
        A_k_new = {}; L_mats = {}
        for qL, items in by_qL.items():
            dL = dL_map[qL]; offs = []; c_tot = 0
            for s, qR, M in items: offs.append((c_tot, c_tot + M.shape[1])); c_tot += M.shape[1]
            mat = np.zeros((dL, c_tot), dtype=np.float32)
            for (s, qR, M), (b0, b1) in zip(items, offs): mat[:, b0:b1] = M
            Qt, Rt = np.linalg.qr(mat.T, mode="reduced")
            L_mats[qL] = Rt.T; Q = Qt.T
            for (s, qR, M), (b0, b1) in zip(items, offs): A_k_new[(qL, s, qR)] = np.ascontiguousarray(Q[:, b0:b1])
        A_next_new = {k0: M0 @ L_mats[k0[2]] for k0, M0 in A_next.items() if k0[2] in L_mats}
        return e0, A_k_new, A_next_new


def fit_mpo_times_mps_f32(mps_src, mpo, n_up, n_dn, chi_fit, n_sweeps=1):
    n_sites = len(mps_src)
    phi = [{ky: M.copy() for ky, M in A.items()} for A in mps_src]
    src_2s = []
    for k in range(n_sites - 1):
        by_qM = {}
        for (qL, s1, qM), M1 in mps_src[k].items(): by_qM.setdefault(qM, []).append((qL, s1, M1))
        th = {}
        for (qM, s2, qR), M2 in mps_src[k + 1].items():
            for qL, s1, M1 in by_qM.get(qM, ()):
                ky = (qL, s1, s2, qR); c = M1 @ M2
                if ky in th: th[ky] += c
                else: th[ky] = c
        src_2s.append(th)
    t1_list = []; t2_list = []
    for k in range(n_sites):
        d1 = {}; d2 = {}
        for wL, wR, op, cf in mpo[k]:
            for so, si, v in OPS_SPARSE[op]:
                d1.setdefault(wL, []).append((wR, so, si, np.float32(cf * v)))
                d2.setdefault((wL, si), []).append((wR, so, np.float32(cf * v)))
        t1_list.append(d1); t2_list.append(d2)

    L_w = [None] * (n_sites + 1); R_w = [None] * (n_sites + 1)
    L_w[0] = {((0, 0), (0, 0), 0): np.ones((1, 1), dtype=np.float32)}
    R_w[n_sites] = {((n_up, n_dn), (n_up, n_dn), 0): np.ones((1, 1), dtype=np.float32)}
    for k in range(n_sites - 1, -1, -1):
        R_w[k] = build_R_mix_f32(R_w[k + 1], phi[k], mps_src[k], mpo[k])

    def update_bond(k, direction):
        th_src = src_2s[k]; L_k = L_w[k]; R_kp2 = R_w[k + 2]
        t1_by_wL = t1_list[k]; t2_by_wM_s2i = t2_list[k + 1]
        th_by_qk_s1i = {}
        for (qkL, s1i, s2i, qkR), M in th_src.items():
            th_by_qk_s1i.setdefault((qkL, s1i), []).append((s2i, qkR, M))
        mids = {}
        for (qbL, qkL, wL), Lmat in L_k.items():
            t1 = t1_by_wL.get(wL)
            if not t1: continue
            for wM, s1o, s1i, val1 in t1:
                tlist = th_by_qk_s1i.get((qkL, s1i))
                if not tlist: continue
                Lm = Lmat if val1 == 1.0 else (val1 * Lmat)
                for s2i, qkR, M in tlist:
                    if (wM, s2i) not in t2_by_wM_s2i: continue
                    mk = (qbL, s1o, wM, s2i, qkR); c = Lm @ M
                    if mk in mids: mids[mk] += c
                    else: mids[mk] = c
        R_by_qk_wR = {}
        for (qbR, qkR, wR), Rmat in R_kp2.items():
            R_by_qk_wR.setdefault((qkR, wR), []).append((qbR, np.ascontiguousarray(Rmat.T)))
        out = {}
        for (qbL, s1o, wM, s2i, qkR), Mid in mids.items():
            for wR, s2o, val2 in t2_by_wM_s2i[(wM, s2i)]:
                rlist = R_by_qk_wR.get((qkR, wR))
                if not rlist: continue
                for qbR, RmT in rlist:
                    ky = (qbL, s1o, s2o, qbR)
                    c = (val2 * (Mid @ RmT)) if val2 != 1.0 else (Mid @ RmT)
                    if ky in out: out[ky] += c
                    else: out[ky] = c
        blocks = {}
        for (qL, s1, s2, qR), M in out.items():
            qM = (qL[0] + QN_LOC[s1][0], qL[1] + QN_LOC[s1][1])
            blocks.setdefault(qM, []).append((qL, s1, s2, qR, M))
        svds = {}; all_sv = []
        for qM, items in blocks.items():
            dL_loc = {qL: M.shape[0] for qL, _, _, _, M in items}
            dR_loc = {qR: M.shape[1] for _, _, _, qR, M in items}
            l_keys = sorted(set((qL, s1) for qL, s1, _, _, _ in items))
            r_keys = sorted(set((s2, qR) for _, _, s2, qR, _ in items))
            l_off = {}; lt = 0
            for qL, s1 in l_keys: d = dL_loc[qL]; l_off[(qL, s1)] = (lt, lt + d); lt += d
            r_off = {}; rt = 0
            for s2, qR in r_keys: d = dR_loc[qR]; r_off[(s2, qR)] = (rt, rt + d); rt += d
            mat = np.zeros((lt, rt), dtype=np.float32)
            for qL, s1, s2, qR, M in items:
                a0, a1 = l_off[(qL, s1)]; b0, b1 = r_off[(s2, qR)]; mat[a0:a1, b0:b1] = M
            U, S, Vt = np.linalg.svd(mat, full_matrices=False)
            svds[qM] = (U, S, Vt, l_keys, r_keys, l_off, r_off)
            for i, sv in enumerate(S): all_sv.append((float(sv), qM, i))
        all_sv.sort(key=lambda t: t[0], reverse=True)
        keep = {}
        for sv, qM, _ in all_sv[:chi_fit]:
            if sv > 1e-7: keep[qM] = keep.get(qM, 0) + 1
        if not keep:
            _, qM0, _ = all_sv[0]; keep[qM0] = 1
        nrm2 = sum(float(np.sum(svds[qM][1][:kc].astype(np.float64) ** 2)) for qM, kc in keep.items())
        inv_n = np.float32(1.0 / math.sqrt(max(nrm2, 1e-30)))
        Ak_n = {}; Akp1_n = {}
        for qM, kc in keep.items():
            U, S, Vt, l_keys, r_keys, l_off, r_off = svds[qM]
            Uk = U[:, :kc]; Sk = S[:kc] * inv_n; Vtk = Vt[:kc, :]
            if direction == "R":
                SVt = Sk[:, None] * Vtk
                for qL, s1 in l_keys: a0, a1 = l_off[(qL, s1)]; Ak_n[(qL, s1, qM)] = np.ascontiguousarray(Uk[a0:a1, :])
                for s2, qR in r_keys: b0, b1 = r_off[(s2, qR)]; Akp1_n[(qM, s2, qR)] = np.ascontiguousarray(SVt[:, b0:b1])
            else:
                US = Uk * Sk[None, :]
                for qL, s1 in l_keys: a0, a1 = l_off[(qL, s1)]; Ak_n[(qL, s1, qM)] = np.ascontiguousarray(US[a0:a1, :])
                for s2, qR in r_keys: b0, b1 = r_off[(s2, qR)]; Akp1_n[(qM, s2, qR)] = np.ascontiguousarray(Vtk[:, b0:b1])
        phi[k] = Ak_n; phi[k + 1] = Akp1_n

    for _ in range(n_sweeps):
        for k in range(n_sites - 1):
            update_bond(k, "R")
            L_w[k + 1] = build_L_mix_f32(L_w[k], phi[k], mps_src[k], mpo[k])
        for k in range(n_sites - 2, -1, -1):
            update_bond(k, "L")
            R_w[k + 1] = build_R_mix_f32(R_w[k + 2], phi[k + 1], mps_src[k + 1], mpo[k + 1])
    return phi


def right_iso_norm_rigorous(A_k, k_idx):
    """Implementation-independent upper bound on max_{qL} ||M_{k,qL}||_2 (zero eigvalsh trust)."""
    by_qL = {}
    for (qL, s, qR), M in A_k.items():
        by_qL.setdefault(qL, []).append(M)
    mx = 0.0
    for qL, ms in by_qL.items():
        dL = ms[0].shape[0]
        c_tot = sum(M.shape[1] for M in ms)
        M_mat = np.concatenate(ms, axis=1)
        m_fn = frob_upper(M_mat)
        if k_idx == 0 and dL == 1:
            mx = max(mx, m_fn)
        else:
            gm = gam(c_tot)
            G = M_mat @ M_mat.T
            e_gemm = gm * m_fn * m_fn + dL * c_tot * ETA_SUB
            diff_fn = frob_upper(G - np.eye(dL, dtype=np.float64))
            eps_iso = (diff_fn + e_gemm) * (1.0 + 16.0 * U_EPS)
            mx = max(mx, math.sqrt(1.0 + eps_iso) * (1.0 + 4.0 * U_EPS))
    return mx


def right_canonicalize_f64(mps_f64):
    n_sites = len(mps_f64)
    mps = [{ky: M.copy() for ky, M in A.items()} for A in mps_f64]
    for k in range(n_sites - 1, 0, -1):
        by_qL = {}
        for (qL, s, qR), M in mps[k].items(): by_qL.setdefault(qL, []).append((s, qR, M))
        new_Ak = {}; L_mats = {}
        for qL, items in by_qL.items():
            dL = items[0][2].shape[0]; offs = []; c_tot = 0
            for s, qR, M in items: offs.append((c_tot, c_tot + M.shape[1])); c_tot += M.shape[1]
            mat = np.zeros((dL, c_tot), dtype=np.float64)
            for (s, qR, M), (b0, b1) in zip(items, offs): mat[:, b0:b1] = M
            Qt, Rt = np.linalg.qr(mat.T, mode="reduced")
            L_mats[qL] = Rt.T; Q = Qt.T
            for (s, qR, M), (b0, b1) in zip(items, offs): new_Ak[(qL, s, qR)] = np.ascontiguousarray(Q[:, b0:b1])
        mps[k] = new_Ak
        mps[k - 1] = {ky: M0 @ L_mats[ky[2]] for ky, M0 in mps[k - 1].items() if ky[2] in L_mats}
    nrm2 = sum(float(np.sum(M * M)) for M in mps[0].values())
    inv = 1.0 / math.sqrt(nrm2)
    mps[0] = {ky: M * inv for ky, M in mps[0].items()}
    return mps


def precompute_mps_cert_norms(mps_f64, n_up, n_dn):
    n_sites = len(mps_f64)
    for k in range(n_sites):
        for (qL, s, qR), M in mps_f64[k].items():
            check(qR == (qL[0] + QN_LOC[s][0], qL[1] + QN_LOC[s][1]), "MPS QN conservation mismatch")
            if k == 0:
                check(qL == (0, 0) and M.shape[0] == 1, "MPS left boundary QN mismatch")
            if k == n_sites - 1:
                check(qR == (n_up, n_dn) and M.shape[1] == 1, "MPS right boundary QN mismatch")
    n_iso = [right_iso_norm_rigorous(mps_f64[k], k) for k in range(n_sites)]
    f_blk = [{ky: frob_upper(M) for ky, M in mps_f64[k].items()} for k in range(n_sites)]
    return n_iso, f_blk


def certify_pair_higham(bra_f64, n_bra, fb_bra, ket_f64, n_ket, fb_ket, mpo_tor, n_up, n_dn):
    n_sites = len(bra_f64)
    R_n = {((n_up, n_dn), (n_up, n_dn)): np.ones((1, 1), dtype=np.float64)}
    d_n = 0.0
    for k in range(n_sites - 1, -1, -1):
        by_qRs_k = {}; by_qRs_b = {}
        fk = fb_ket[k]; fb = fb_bra[k]
        for ky, M in ket_f64[k].items(): by_qRs_k.setdefault((ky[2], ky[1]), []).append((ky[0], M, fk[ky]))
        for ky, M in bra_f64[k].items(): by_qRs_b.setdefault((ky[2], ky[1]), []).append((ky[0], M, fb[ky]))
        R_prev = {}; loc_err = 0.0; n_loc = 0
        for (qbR, qkR), Rmat in R_n.items():
            r_fn = frob_upper(Rmat)
            for s in range(4):
                kl = by_qRs_k.get((qkR, s)); bl = by_qRs_b.get((qbR, s))
                if not kl or not bl: continue
                for qkL, Ak, ak_fn in kl:
                    d1 = Ak.shape[1]; g1 = gam(d1)
                    tmp = Ak @ Rmat.T
                    e_tmp = g1 * ak_fn * r_fn + math.sqrt(tmp.size) * d1 * ETA_SUB
                    for qbL, Ab, ab_fn in bl:
                        d2 = Ab.shape[1]; g2 = gam(d2)
                        c = Ab @ tmp.T
                        e_c = ab_fn * e_tmp + g2 * ab_fn * (ak_fn * r_fn + e_tmp) + math.sqrt(c.size) * d2 * ETA_SUB
                        ky = (qbL, qkL)
                        if ky in R_prev:
                            R_prev[ky] = R_prev[ky] + c
                            loc_err += e_c + U_EPS * frob_upper(R_prev[ky])
                            n_loc += 2
                        else:
                            R_prev[ky] = c
                            loc_err += e_c
                            n_loc += 1
        R_n = R_prev
        d_n = (n_bra[k] * n_ket[k] * d_n + loc_err / (1.0 - gam(n_loc + 4))) * (1.0 + 32.0 * U_EPS)
    Sm = float(R_n.get(((0, 0), (0, 0)), np.zeros((1, 1)))[0, 0])
    Sr = float(d_n)

    R = {((n_up, n_dn), (n_up, n_dn), 0): np.ones((1, 1), dtype=np.float64)}
    delta_w = {0: 0.0}
    for k in range(n_sites - 1, -1, -1):
        by_qRs_k = {}; by_qRs_b = {}
        fk = fb_ket[k]; fb = fb_bra[k]
        for ky, M in ket_f64[k].items(): by_qRs_k.setdefault((ky[2], ky[1]), []).append((ky[0], M, fk[ky]))
        for ky, M in bra_f64[k].items(): by_qRs_b.setdefault((ky[2], ky[1]), []).append((ky[0], M, fb[ky]))
        by_wR = {}
        for wL, wR, op, cf in mpo_tor[k]:
            for so, si, v in OPS_SPARSE[op]:
                by_wR.setdefault(wR, []).append((wL, so, si, float(cf * v)))

        prop_w = {}; cnt_p = {}
        nb_nk = n_bra[k] * n_ket[k]
        for wL, wR, op, cf in mpo_tor[k]:
            dw = delta_w.get(wR, 0.0)
            if dw != 0.0:
                prop_w[wL] = prop_w.get(wL, 0.0) + abs(float(cf)) * nb_nk * dw
                cnt_p[wL] = cnt_p.get(wL, 0) + 1

        R_prev = {}; loc_w = {}; cnt_l = {}
        for (qbR, qkR, wR), Rmat in R.items():
            tl = by_wR.get(wR)
            if not tl: continue
            r_fn = frob_upper(Rmat)
            tmp_cache = {}
            for wL, so, si, val in tl:
                kl = by_qRs_k.get((qkR, si)); bl = by_qRs_b.get((qbR, so))
                if not kl or not bl: continue
                tlist = tmp_cache.get(si)
                if tlist is None:
                    tlist = []
                    for qkL, Ak, ak_fn in kl:
                        d1 = Ak.shape[1]; g1 = gam(d1)
                        tmp = Ak @ Rmat.T
                        e_tmp = g1 * ak_fn * r_fn + math.sqrt(tmp.size) * d1 * ETA_SUB
                        tlist.append((qkL, ak_fn, np.ascontiguousarray(tmp.T), e_tmp))
                    tmp_cache[si] = tlist
                for qkL, ak_fn, tmpT, e_tmp in tlist:
                    for qbL, Ab, ab_fn in bl:
                        d2 = Ab.shape[1]; g2 = gam(d2)
                        c_raw = Ab @ tmpT
                        e_raw = ab_fn * e_tmp + g2 * ab_fn * (ak_fn * r_fn + e_tmp) + math.sqrt(c_raw.size) * d2 * ETA_SUB
                        c = val * c_raw if val != 1.0 else c_raw
                        e_c = (abs(val) * e_raw + U_EPS * frob_upper(c)) if val != 1.0 else e_raw
                        ky = (qbL, qkL, wL)
                        if ky in R_prev:
                            R_prev[ky] = R_prev[ky] + c
                            loc_w[wL] = loc_w.get(wL, 0.0) + e_c + U_EPS * frob_upper(R_prev[ky])
                            cnt_l[wL] = cnt_l.get(wL, 0) + 2
                        else:
                            R_prev[ky] = c
                            loc_w[wL] = loc_w.get(wL, 0.0) + e_c
                            cnt_l[wL] = cnt_l.get(wL, 0) + 1
        R = R_prev
        delta_w = {}
        for w in set(prop_w) | set(loc_w):
            v = (prop_w.get(w, 0.0) / (1.0 - gam(cnt_p.get(w, 0) + 4))
                 + loc_w.get(w, 0.0) / (1.0 - gam(cnt_l.get(w, 0) + 4)))
            delta_w[w] = v * (1.0 + 32.0 * U_EPS)
    Hm = float(R.get(((0, 0), (0, 0), 0), np.zeros((1, 1)))[0, 0])
    Hr = float(delta_w.get(0, 0.0))
    return Sm, Sr, Hm, Hr


def certify_ub_dmrg_krylov():
    Lx, Ly = 8, 8; n_sites = 64; n_up = 28; n_dn = 28
    y_seq = [0, 7, 1, 6, 2, 5, 3, 4]
    coords = [(x, y) for x in range(Lx) for y in y_seq]
    idx_of = {c: i for i, c in enumerate(coords)}

    bonds_cyl, bonds_tor, bonds_wrap = [], [], []
    for x in range(Lx):
        for y in range(Ly):
            a = idx_of[(x, y)]
            by = idx_of[(x, (y + 1) % Ly)]
            bonds_cyl.append((min(a, by), max(a, by)))
            bonds_tor.append((min(a, by), max(a, by)))
            bx = idx_of[((x + 1) % Lx, y)]
            bonds_tor.append((min(a, bx), max(a, bx)))
            if x + 1 < Lx:
                bonds_cyl.append((min(a, bx), max(a, bx)))
            else:
                bonds_wrap.append((min(a, bx), max(a, bx)))
    bonds_cyl = sorted(set(bonds_cyl))
    bonds_tor = sorted(set(bonds_tor))
    bonds_wrap = sorted(set(bonds_wrap))
    check(len(bonds_tor) == 128 and len(bonds_wrap) == 8 and len(bonds_cyl) == 120, "Torus bond count mismatch")

    mpo_cyl = build_sparse_mpo(n_sites, bonds_cyl, 8.0)
    mpo_tor = build_sparse_mpo(n_sites, bonds_tor, 8.0)
    mpo_wrap = build_sparse_mpo(n_sites, bonds_wrap, 0.0)

    # Anti-phase period-4 vertical stripe product state in exact (N_up=28, N_dn=28) sector
    holes = {(1, 0), (1, 2), (1, 4), (1, 6), (5, 1), (5, 3), (5, 5), (5, 7)}
    pat = [0 if (x, y) in holes else (1 if ((x + y + (1 if 1 < x < 5 else 0)) % 2 == 0) else 2) for x, y in coords]
    check(sum(1 for s in pat if s == 1) == n_up and sum(1 for s in pat if s == 2) == n_dn, "Initial particle count mismatch")
    mps = []; q = (0, 0)
    for k in range(n_sites):
        s = pat[k]
        qn = (q[0] + QN_LOC[s][0], q[1] + QN_LOC[s][1])
        mps.append({(q, s, qn): np.ones((1, 1), dtype=np.float32)})
        q = qn
    check(q == (n_up, n_dn), "Initial MPS quantum number mismatch")

    R_env = [None] * (n_sites + 1); L_env = [None] * (n_sites + 1)
    R_env[n_sites] = {((n_up, n_dn), (n_up, n_dn), 0): np.ones((1, 1), dtype=np.float32)}
    for k in range(n_sites - 1, -1, -1):
        R_env[k] = build_R_mix_f32(R_env[k + 1], mps[k], mps[k], mpo_cyl[k])
    L_env[0] = {((0, 0), (0, 0), 0): np.ones((1, 1), dtype=np.float32)}

    for chi in (96, 224, 416, 672, 1024):
        for k in range(n_sites - 1):
            _, mps[k], mps[k + 1] = optimize_2site_f32(
                k, L_env[k], R_env[k + 2], mps[k], mps[k + 1], mpo_cyl[k], mpo_cyl[k + 1], chi, "R", n_lanczos=4)
            L_env[k + 1] = build_L_mix_f32(L_env[k], mps[k], mps[k], mpo_cyl[k])
        for k in range(n_sites - 2, -1, -1):
            _, mps[k], mps[k + 1] = optimize_2site_f32(
                k, L_env[k], R_env[k + 2], mps[k], mps[k + 1], mpo_cyl[k], mpo_cyl[k + 1], chi, "L", n_lanczos=4)
            R_env[k + 1] = build_R_mix_f32(R_env[k + 2], mps[k + 1], mps[k + 1], mpo_cyl[k + 1])

    for k in range(n_sites - 1):
        _, mps[k], mps[k + 1] = optimize_1site_f32(
            k, L_env[k], R_env[k + 1], mps[k], mps[k + 1], mpo_cyl[k], "R", n_lanczos=4)
        L_env[k + 1] = build_L_mix_f32(L_env[k], mps[k], mps[k], mpo_cyl[k])
    for k in range(n_sites - 1, 0, -1):
        _, mps[k], mps[k - 1] = optimize_1site_f32(
            k, L_env[k], R_env[k + 1], mps[k], mps[k - 1], mpo_cyl[k], "L", n_lanczos=4)
        R_env[k] = build_R_mix_f32(R_env[k + 1], mps[k], mps[k], mpo_cyl[k])

    del L_env, R_env, mpo_cyl
    phi_wrap = fit_mpo_times_mps_f32(mps, mpo_wrap, n_up, n_dn, chi_fit=448, n_sweeps=1)
    del mpo_wrap

    b0 = right_canonicalize_f64([{ky: M.astype(np.float64) for ky, M in A.items()} for A in mps])
    del mps
    b1 = right_canonicalize_f64([{ky: M.astype(np.float64) for ky, M in A.items()} for A in phi_wrap])
    del phi_wrap
    n0, f0 = precompute_mps_cert_norms(b0, n_up, n_dn)
    n1, f1 = precompute_mps_cert_norms(b1, n_up, n_dn)
    basis = [(b0, n0, f0), (b1, n1, f1)]

    S_m = np.zeros((2, 2)); S_r = np.zeros((2, 2))
    H_m = np.zeros((2, 2)); H_r = np.zeros((2, 2))
    for i in range(2):
        for j in range(i, 2):
            sm, sr, hm, hr = certify_pair_higham(*basis[i], *basis[j], mpo_tor, n_up, n_dn)
            S_m[i, j] = S_m[j, i] = sm; S_r[i, j] = S_r[j, i] = sr
            H_m[i, j] = H_m[j, i] = hm; H_r[i, j] = H_r[j, i] = hr

    # Untrusted generalized eigensolve ONLY to pick rational trial weights c_rat
    L_ch = np.linalg.cholesky(0.5 * (S_m + S_m.T))
    Li = np.linalg.inv(L_ch)
    _, ec = np.linalg.eigh(Li @ H_m @ Li.T)
    c_f = Li.T @ ec[:, 0]
    c_f /= np.linalg.norm(c_f)
    c_rat = [Fraction.from_float(float(v)).limit_denominator(100000) for v in c_f]

    # Exact Fraction certification of c^T H c / (64 * c^T S c)
    num_hi = Fraction(0); den_lo = Fraction(0); den_hi = Fraction(0)
    for i in range(2):
        for j in range(2):
            cc = c_rat[i] * c_rat[j]
            hm_q = Fraction.from_float(float(H_m[i, j])); hr_q = Fraction.from_float(float(H_r[i, j]))
            sm_q = Fraction.from_float(float(S_m[i, j])); sr_q = Fraction.from_float(float(S_r[i, j]))
            num_hi += cc * hm_q + abs(cc) * hr_q
            den_lo += cc * sm_q - abs(cc) * sr_q
            den_hi += cc * sm_q + abs(cc) * sr_q
    check(den_lo > 0 and num_hi < 0, "Certified Rayleigh quotient invalid sign")
    return num_hi / (64 * den_hi), float(np.max(S_r)), float(np.max(H_r))


# =============================================================================
# PART 3: Startup Exact Fock-Space Self-Tests (MPO + DQG + 2x2 Cluster)
# =============================================================================
def run_self_tests():
    # (A) Verify Jordan-Wigner Hubbard MPO vs exact Fock ED on a 4-site ring (2+2, U=8)
    cl2 = build_cluster_2x2(2)
    t_ring = np.zeros((4, 4), dtype=np.float64)
    for a, b in [(0, 1), (1, 2), (2, 3), (0, 3)]:
        t_ring[a, b] = t_ring[b, a] = -1.0
    Vud_ring = np.zeros((16, 16), dtype=np.float64)
    for a in range(4):
        Vud_ring[a * 4 + a, a * 4 + a] = 8.0
    H_ed = build_cluster_H_block(cl2, t_ring, Vud_ring, np.zeros((6, 6)), 2, 2)
    e0_ed = float(np.min(np.linalg.eigvalsh(H_ed)))
    lam_ch = float(certify_min_eig_cholesky(H_ed, delta_A_F=1e-13))
    check(abs(lam_ch - e0_ed) < 1e-7 and lam_ch <= e0_ed, "Cholesky-Weyl self-test failed")

    # Exact MPS representation of ground state on 4-site ring via 2-site DMRG + Higham cert
    mpo4 = build_sparse_mpo(4, [(0, 1), (0, 3), (1, 2), (2, 3)], 8.0)
    mps4 = []; q = (0, 0)
    for k, s in enumerate((1, 2, 1, 2)):
        qn = (q[0] + QN_LOC[s][0], q[1] + QN_LOC[s][1])
        mps4.append({(q, s, qn): np.ones((1, 1), dtype=np.float32)}); q = qn
    Re = [None] * 5; Le = [None] * 5
    Re[4] = {((2, 2), (2, 2), 0): np.ones((1, 1), dtype=np.float32)}
    for k in range(3, -1, -1): Re[k] = build_R_mix_f32(Re[k + 1], mps4[k], mps4[k], mpo4[k])
    Le[0] = {((0, 0), (0, 0), 0): np.ones((1, 1), dtype=np.float32)}
    for _ in range(3):
        for k in range(3):
            _, mps4[k], mps4[k + 1] = optimize_2site_f32(k, Le[k], Re[k + 2], mps4[k], mps4[k + 1], mpo4[k], mpo4[k + 1], 16, "R", n_lanczos=8)
            Le[k + 1] = build_L_mix_f32(Le[k], mps4[k], mps4[k], mpo4[k])
        for k in range(2, -1, -1):
            _, mps4[k], mps4[k + 1] = optimize_2site_f32(k, Le[k], Re[k + 2], mps4[k], mps4[k + 1], mpo4[k], mpo4[k + 1], 16, "L", n_lanczos=8)
            Re[k + 1] = build_R_mix_f32(Re[k + 2], mps4[k + 1], mps4[k + 1], mpo4[k + 1])
    b4 = right_canonicalize_f64([{ky: M.astype(np.float64) for ky, M in A.items()} for A in mps4])
    n4, f4 = precompute_mps_cert_norms(b4, 2, 2)
    sm, sr, hm, hr = certify_pair_higham(b4, n4, f4, b4, n4, f4, mpo4, 2, 2)
    check(abs(hm / sm - e0_ed) < 1e-5 and sr < 1e-11 and hr < 1e-10, "4-site MPO vs Fock ED mismatch")

    # (B) Verify 2x2 cluster Fourier adjoint identity on exact Fock-space states (including S=1!)
    rng = np.random.default_rng(2026)
    M2 = 4
    t_r = rng.standard_normal((4, 4)); t_r = 0.5 * (t_r + t_r.T)
    Vu_r = rng.standard_normal((16, 16)); Vu_r = 0.5 * (Vu_r + Vu_r.T)
    V4 = Vu_r.reshape((4, 4, 4, 4)); Vu_r = 0.5 * (V4 + np.transpose(V4, (1, 0, 3, 2))).reshape((16, 16))
    Vs_r = rng.standard_normal((6, 6)); Vs_r = 0.5 * (Vs_r + Vs_r.T)
    dc_n = 2.0 * np.einsum("ab,kab->k", t_r, cl2["cos_kr"])
    dc_Dud = M2 * np.einsum("qki,ij,qlj->qkl", cl2["U_q"], Vu_r, cl2["U_q"].conj()).real
    dc_Duu = (2.0 * M2) * np.einsum("qki,ij,qlj->qkl", cl2["U_q_uu"], Vs_r, cl2["U_q_uu"].conj()).real
    dc_n = sum(dc_n[p] for p in cl2["d4_perms"]) / 8.0
    dc_Dud = sum(dc_Dud[p[:, None, None], p[None, :, None], p[None, None, :]] for p in cl2["d4_perms"]) / 8.0
    dc_Duu = sum(dc_Duu[p[:, None, None], p[None, :, None], p[None, None, :]] for p in cl2["d4_perms"]) / 8.0
    n_t = rng.standard_normal(M2); n_t = sum(n_t[p] for p in cl2["d4_perms"]) / 8.0
    Du_t = rng.standard_normal((M2, M2, M2)); Du_t = 0.5 * (Du_t + np.swapaxes(Du_t, 1, 2))
    Du_t = sum(Du_t[p[:, None, None], p[None, :, None], p[None, None, :]] for p in cl2["d4_perms"]) / 8.0
    Ds_t = rng.standard_normal((M2, M2, M2)); Ds_t = 0.5 * (Ds_t + np.swapaxes(Ds_t, 1, 2))
    Ds_t = sum(Ds_t[p[:, None, None], p[None, :, None], p[None, None, :]] for p in cl2["d4_perms"]) / 8.0
    g_c = (2.0 / M2) * np.einsum("k,kab->ab", n_t, cl2["cos_kr"])
    Gud_c = np.einsum("qki,qkl,qlj->ij", cl2["U_q"].conj(), Du_t, cl2["U_q"]).real
    Guu_c = 2.0 * np.einsum("qki,qkl,qlj->ij", cl2["U_q_uu"].conj(), Ds_t, cl2["U_q_uu"]).real
    lhs = float(np.sum(dc_n * n_t) + np.sum(dc_Dud * Du_t) + np.sum(dc_Duu * Ds_t)) / M2
    rhs = float(np.sum(t_r * g_c) + np.sum(Vu_r * Gud_c) + np.sum(Vs_r * Guu_c))
    check(abs(lhs - rhs) < 1e-12, f"Cluster Fourier adjoint mismatch: {abs(lhs - rhs)}")

    # (C) Verify exact DQG positivity & adjoint identity on BOTH S=0 and S=1 Fock eigenstates on 2x2 torus!
    M2, _, add2, sub2, _, d4_2, _, _, _ = make_d4_tables(2)
    ar2 = np.arange(M2)
    P_g, K_g, K2_g = np.meshgrid(ar2, ar2, ar2, indexing="ij")
    KP = add2[K_g, P_g]; K2P = add2[K2_g, P_g]; Qpk = add2[KP, K2_g]
    Qg, Ag, Cg = np.meshgrid(ar2, ar2, ar2, indexing="ij")
    P1 = sub2[add2[Ag, Cg], Qg]; K1 = sub2[Qg, Cg]; K21 = sub2[Qg, Ag]
    P2m = sub2[Ag, Cg]; K2m = Cg; K22 = sub2[Qg, Ag]
    qmk2 = sub2[ar2[:, None], ar2[None, :]]; kp2 = add2[ar2[None, :], ar2[:, None]]
    m2k = np.ones((M2, M2)); m2k[add2[ar2, ar2], ar2] = 0.0
    P2g, K2g = np.meshgrid(ar2, ar2, indexing="ij"); KmP = sub2[K2g, P2g]
    # True 2x2 periodic torus Hamiltonian on [(0,0)=0, (1,0)=1, (0,1)=2, (1,1)=3]:
    t_tor2 = np.zeros((4, 4), dtype=np.float64)
    for a, b in [(0, 1), (0, 2), (1, 3), (2, 3)]:
        t_tor2[a, b] = t_tor2[b, a] = -2.0
    H_tor2 = build_cluster_H_block(cl2, t_tor2, Vud_ring, np.zeros((6, 6)), 2, 2)
    ev2, ec2 = np.linalg.eigh(H_tor2)
    # Build exact momentum-space 1-spin operators c+_k c_l in (n_s=2) sector on 2x2 torus:
    # coords = [(0,0),(1,0),(0,1),(1,1)], k_coords = [(0,0),(0,1),(1,0),(1,1)]
    F2 = np.array([[0.5, 0.5, 0.5, 0.5], [0.5, 0.5, -0.5, -0.5],
                   [0.5, -0.5, 0.5, -0.5], [0.5, -0.5, -0.5, 0.5]], dtype=np.float64)
    CCk = np.einsum("ka,lb,abij->klij", F2, F2, cl2["CC"][2])
    # Exact Z_2 x Z_2 translation operators T_r on the 2-particle sector (permutes sites with fermionic signs!)
    t_perms = [[0, 1, 2, 3], [1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]]
    st2 = cl2["sec_states"][2]; imap2 = {s: i for i, s in enumerate(st2)}
    T_mats = []
    for tp in t_perms:
        Tm = np.zeros((6, 6), dtype=np.float64)
        for col, st in enumerate(st2):
            occ = [i for i in range(4) if (st >> i) & 1]
            new_occ = [tp[i] for i in occ]
            sgn = -1.0 if new_occ[0] > new_occ[1] else 1.0
            row = imap2[(1 << new_occ[0]) | (1 << new_occ[1])]
            Tm[row, col] = sgn
        T_mats.append(Tm)
    # Test eigenstates spanning both S=0 (singlet) and S=1 (triplet) sectors!
    for eidx in (0, 1, 2, 5):
        psi0 = ec2[:, eidx].reshape((6, 6))
        # Translation + spin-flip averaged density matrix rho = (1/8) sum_r (|T_r psi><T_r psi| + spin-flip)
        psis = []
        for Tm in T_mats:
            pt = Tm @ psi0 @ Tm.T
            psis.append(pt)
            psis.append(pt.T)
        rho_u = sum(p @ p.T for p in psis) / float(len(psis))
        n_k = np.einsum("kij,ji->k", CCk[ar2, ar2], rho_u)
        Dud_s = np.zeros((M2, M2, M2))
        Duu_s = np.zeros((M2, M2, M2))
        for q in range(M2):
            for a in range(M2):
                qa = int(sub2[q, a])
                for c in range(M2):
                    qc = int(sub2[q, c])
                    Dud_s[q, a, c] = sum(float(np.sum(p * (CCk[a, c] @ p @ CCk[qa, qc].T))) for p in psis) / float(len(psis))
                    op_uu = CCk[a, c] @ CCk[qa, qc] - (CCk[a, qc] if qa == c else 0.0)
                    Duu_s[q, a, c] = float(np.trace(op_uu @ rho_u))
        n_k = sum(n_k[p] for p in d4_2) / 8.0
        Dud_s = sum(Dud_s[p[:, None, None], p[None, :, None], p[None, None, :]] for p in d4_2) / 8.0
        Duu_s = sum(Duu_s[p[:, None, None], p[None, :, None], p[None, None, :]] for p in d4_2) / 8.0
        Qud = Dud_s.copy(); Qud[:, ar2, ar2] += 1.0 - n_k[None, :] - n_k[qmk2]
        Quu = Duu_s.copy(); tq = (1.0 - n_k[None, :] - n_k[qmk2]) * m2k
        Quu[:, ar2, ar2] += tq; Quu[ar2[:, None], ar2[None, :], qmk2] -= tq
        Gud = -Dud_s[Qpk, KP, K2P]; Gud[:, ar2, ar2] += n_k[kp2]
        Gp = -Duu_s[Qpk, KP, K2P] + Dud_s[Qpk, KP, K_g]; Gp[:, ar2, ar2] += n_k[kp2]
        Gm = -Duu_s[Qpk, KP, K2P] - Dud_s[Qpk, KP, K_g]; Gm[:, ar2, ar2] += n_k[kp2]
        Gp0 = np.zeros((M2 + 1, M2 + 1)); Gp0[0, 0] = 1.0
        Gp0[0, 1:] = math.sqrt(2.0) * n_k; Gp0[1:, 0] = math.sqrt(2.0) * n_k; Gp0[1:, 1:] = Gp[0]
        for blk in (Dud_s, Duu_s, Qud, Quu, Gud, Gp, Gm):
            for q in range(M2):
                check(float(np.min(np.linalg.eigvalsh(0.5 * (blk[q] + blk[q].T)))) >= -1e-11, "DQG primal PSD check failed")
        check(float(np.min(np.linalg.eigvalsh(0.5 * (Gp0 + Gp0.T)))) >= -1e-11, "DQG Gp0 PSD check failed")
        # Random PSD duals S1..S7, S6_0
        S_t = []
        for _ in range(7):
            Z = rng.standard_normal((M2, M2, 3))
            S_t.append(np.einsum("qik,qjk->qij", Z, Z))
        Z60 = rng.standard_normal((M2 + 1, 3)); S60 = Z60 @ Z60.T
        S_t[5][0] = S60[1:, 1:]
        primal_ip = (float(np.sum(S_t[0] * Dud_s) + np.sum(S_t[1] * Duu_s) + np.sum(S_t[2] * Qud)
                           + np.sum(S_t[3] * Quu) + np.sum(S_t[4] * Gud) + np.sum(S_t[5][1:] * Gp[1:])
                           + np.sum(S_t[6] * Gm) + np.sum(S60 * Gp0)))
        d4t = (S_t[3][:, ar2, ar2] - S_t[3][ar2[:, None], ar2[None, :], qmk2]) * m2k
        cS = float(np.sum(S_t[2][:, ar2, ar2]) + np.sum(d4t) + S60[0, 0])
        gn = (-(np.sum(S_t[2][:, ar2, ar2], axis=0) + np.sum(S_t[2][ar2[:, None], qmk2, qmk2], axis=0))
              - (np.sum(d4t, axis=0) + np.sum(d4t[ar2[:, None], qmk2], axis=0))
              + np.sum((S_t[4] + S_t[5] + S_t[6])[P2g, KmP, KmP], axis=0) + 2.0 * math.sqrt(2.0) * S60[0, 1:])
        Wud = S_t[0] + S_t[2] - S_t[4][P1, K1, K21] + (S_t[5] - S_t[6])[P2m, K2m, K22]
        Wuu = S_t[1] + S_t[3] - (S_t[5] + S_t[6])[P1, K1, K21]
        dual_ip = cS + float(np.dot(gn, n_k) + np.sum(Wud * Dud_s) + np.sum(Wuu * Duu_s))
        check(abs(primal_ip - dual_ip) < 1e-11 and primal_ip >= -1e-11, f"DQG adjoint mismatch: {abs(primal_ip - dual_ip)}")


# =============================================================================
# Embedded DQG + 2x2 Plaquette Dual Certificate (int16-quantized Z factors,
# Y_b^{(q)} = Z_b^{(q)} (Z_b^{(q)})^T >= 0 by construction; zlib + base85).
# =============================================================================
CERT_B85 = """
c-nNl1z1$y_dR^>G&6Kd2~vWHfrvT-h+>1-idbNaiLL02ohWvT-5nSx*oX)sAgG9RcQbYGd$))Cz~}pae?AY6%sD&G+H0?UE+9Sc
eI0ArH#W|D?((~(so&!o{87=AFW=)5>!0Si`K<Nc-L}5G8Gqi?w!X9NeMy_0xb5>;m-J4@2jqGW7g=Vl-4f^B#o~p~>qMM)p~kw6
1znGNH@3ZBc=T-lNJ*NvKJi1HQ-9st^5ddy6MtTbyJ?R1-$wZTWumAi?ZQ;=<)597@E=`?`y;}B_O<Q5lYrmXFFqq!@AEY-J4CIn
-1RIDtrFc`zUpM$hF!UD3c_5xSJ=OEN;`JY`#@WK^jgvLj{9uynPc}zpBPP!+Y*RhSJ~(N+kc?VubC`5rnSgBuHg;d->1#*rI7OM
#J-2Twc7SQyS!#*;P7X03zGKF9dc0LTjr1b5ub3L3j`7W-cOBjQ4rC+;)p4sS-VRPc;}p){vk7buJ_J1oMyD;GyXh&U+~j3IPm%*
@2PEZ(>`E-S56GJn$YuUoc0Tx*OxXN9aazC^>SKdob}!V|Kc@9VLzO`UAe<b55+aK;rh1?mjZ5RkI|;V-s%&0UtTQs7c9g$XSLyZ
r46^zZWx~-ZTakJd;R(m+wE<`!+JKxCo&nwc`_QGOCiR1mbBILQyX7MK8_dAhJ#OAeP_4jk<nJ)<!$~Cw4L`y8($*Y-e2Fw7tc0)
)?LQ9dtAonJFJ1v>(|D|>bAO?x8YND2Jd67$LIXjh8I)cZJD?pe~#gOC)@Iz(1t@`TitF=#`Rs>R?nqv=VJUUKe7+=q%Hp~E3y4<
3co)i4fCY;L~MV#EsjsyxlXs`|E8@T6WZ!7)4=C7ZL8ysHk{(yaGumw$B``j{?|6Y)ot%rw)JIsTirw2{5);TV|iO2?QPp1)t1jd
N6dS}BwX*wZFPIzcHR)CAKT8G*XDmuo1d7r{GL_5HMn6G6E`|iYw40c`{MR|dnYeDwA#BW_1|lp{h@#Fd-oYUcJ%6Pf!?FPEuCXq
`7%yfvfL+P)f(?!rTDe-@N2dF*(7h_VZ7h2@sz^MH#+Xpk~ONc?>om0ZreBXJNDnDZGCQ=pD6r(+=e#)pW5=d-<F>&(d%TyksIE%
L#LqZuxs8IocjNI-*CYj^<Ug*#5(FdFlm;dThK1=lvNdb<U6l;UvSZS>bI9(pAh=j%kqe~?C_51sw)xRvM7hL6JDphWvr?8kBX0b
ThDM^-Z<=pH+pZaHQM-$xAm-U^X$8y_0DZPk@j`+Iq%Pt>Xxy;J@kI_sKRJN&OPs3CqZ4k?=^1}Znk85*?Di-6ECwKgHC(PrkzdJ
_;$-Xx7Wld_NU9<DC5?GnKRCMTgQc3cRz5(8*QjGbFMk(Eju=Sqv4|q-nm_7pWJ1C$s48hpXo6As(0k{{I8v7T=(u-O!6cLZ+aUH
GOiI1ra#<u)M8C(r1;E0zNFg2Qc^{KeAyT9@8hb2okZN%R5CQ;lw^qGHc8&4Ldoo;a>*=beNXs^F*xjL{_VUMqW`EU^q)V6o8j+C
oXRG6T|t#tDXH1iA7U1P&?m}*-fcj?f0_Q^vbwSNaPtM*s3U@{4m|V?$=I8e2%SZXSk5T41)*cr2wmXx;e0gMXVaCur9LD%fGYL;
)u(17<j%RHYk-_p2=UAjI%RjSI+}CXF-^Vx;i4dj{IFCa>6n-MaD=Kni+?0r!)JtS<B~ASup0YHR8FX=qB7VWeJ%ajodv!WR4)qW
HHSK`&Y+G7I_9<d?@t2q;-Yg1pK$;xr2SV>9nWahvI)T%&mkp^#03%|3u?eW9Plos8g^}?tXg1K0GUMGr1vyao7G#$Yv?Y$Bbcmc
MJShjPh+Fb^Xkjm2ChL|SMns)uh|N@w<y&9NV_3RxKUoD`mG<!om7k5D$`tAR{PpzFXsIgN{;m{=XDNh9pO6kCnX*3dcv%Co}l$v
UgL;_N3l05=X*FNko}Z4E(mqAyxdC2BGrHpd=xg>4`Hc~CtP@>vnu7!8zuPqVpL;Aw7zy(<3z}YyDlukz6AGzV!+oLZa4vX<x~CS
jof6aUems5quiX0^V;w^{ukusMh1{@Mj_flZe`s?Qz<y35g(uNdG(H3IAbr0M{{Bu2hog}Lxr|vP#F7JO2ED=x%w|)A5QF5oTNT$
SRqYCKe={8G6fNfR1Q@TvA@HH&k%9CsbO(X+Ww-((#mm-e{-V#A{3bbr;P1O$Zm!avbVWkf@hb0p`Nk>pIq*jGs@xiea$@E{;j>U
muWfk9vBUAPg=5c+wrc?R%$;EVfi;;gaWMdi?+~yedi%$=4NGKFOF5c`ry#(!TPY$I|TTe9<LR8*FmU#=}$brclM!r?5pn%k4W%U
*=f2d<TbN-T;pMbsJ~sTAumdb^CD!EBOtF-B8UrT%%>FUM1gk0V+yKm&c<h~OhZX<M#Jg@$X`AGEJAm56P3;?U?DJieikq~O}+Fd
F#3(Mr|oayhedtMDSnOB-i+5SP{$Ky$yQLutG<GJP{%vO0h6cf>!U9B8~;lybcU@^8?s-fl_7`h6PESe0ol7)@bb5f1RR#O6evt=
SJ@%-yjveRLZew*YMh58KJuE?eIq5+P`RCc(3{>@et?_OJ%?s=mI5Jx#lS3&<ZyCc;ek-E%?e8w3-Cor3lxV1tL)1DfUmDS>?`q6
#!K+k7tJn(yr#!H+_rg=XFIk5Ds-qG=e2a3+hNG-sN60a&iKVBs8x|W^yjnh!25+o_>2jUG^62+SSLQb|6iRjc-K)U63B#~{ggRr
2u<gAvs})?b%#8mI~Mh2si8YUSoMDX4N$j-IfP7#@{2GhioXIUd}&qyCp1)q%<c4;B!t2gM7a%>(j6nwS^!9#HV-
EO35X1yI{x``1?O}1IlLCFr=%@xN{W3Q;8I38sAp<NU-JsL6X5H-TKh51E5MqPZlSEqI_CB2!yq=~<w1Bj;xk@u{gEH3hW+hlJf1
+Z;Ea`eVHD=qgc^5F1{)NtonPHqhaG`mi+O*#VC=8*d7WQ6j&SXWy@!9}2*Caeb<PCW@%MzBQJw$X*X&rw!{JFwppLx!^a9KYOYY
K^{aGfq9Xa9d?>q!JLC9Lzm|v7pn4)K@4b_of+lkZWfJAzM!V+`!u)vaA_Gf=qN3LePboU2e6UeYq%=^0z4M#8iX|C(YdymL38z8
TNoRmMfhlp0ayfsdP(>nH0P)zGsIO8{@ps;=&SD!`41kR|Ve*Gl&*?@kzl2;YDw|Ol0mU>Np)Ume>U69+q-Y&jef_37aXlZ4z&EK
4kIzdTqhJj8TFquGN&1pC~{#SF|4BL*H^JPQAGRVH(@4Oo87bSg|V`T<ZYuB$qY+o^O;+#oegtgG-$?pkc8#@2#sD*Ba4~K)V%O#
bau&y39xF_mj9c<H4S0_hMQpjsNxrU21x{>>tSFhO{b=2tiUpqbEjI${&!t=3^zAIEw|DBJUP`&`>V-oR@z_UY2Y*vq_uAz>zW4P
W%9he<^728QXhd%Q(6}{>C*l`Z+^yu#Z5qsJW<lvd6mq+mjr|r$?IMZ6kUiF1KCj9gu@O=D{Kb=oWm$N#~N0POuFLcMBE=T2f)+%
zZ@}GTw>DY1BYDRnbgRiTKR07ZKL;;WWn4XXSncGQ*E|Awl!i~gtfUPVkF_jumb-V-Ys2#2cXVg>YhKcty?-mo~vEuYAx5b7-FNr
rtl47fwb0m3_G$lv+J4lY793k=494YZknI*Y$;+`btfxvTCskvv#^R1qhJ{RdrTp$hLReI#VC4A{Hjr1j^D{D396#crN=&ccFgLe
echxR64q5tk!MdBTO>2`~vef*$))9-$uKhlY!R+T0~m35~?_B|0gp@&du141H1(#P1Tg^+PomF_xPL+0l8ElL<c+tMYBqpy9@^=s
*-{7{b&J7#^$bo$?hCGtJDLhueB`T{mmYY*?gJ1R}_4v1n(M{S~5{QpKd(-}vBOoQpObVCm0e={}IhD`I6-&xaDJZcGg!%9MRC|&
(sZOn3D$Mby@Y3v`GxlXX-GFyR`pn+;PN{32U_h2zQx~pJEaf5Rm$^JwpHoa!wMx9y3go1KF9!OuLC`&C`r#Ze~f5T-ZWaFKp$NK
g<Uz&Y1Vzo}{ODhr$(rSDYcYoZRmOgPbik7^t>qjl;jjQclRgu)(OvuvR%$^PZ^XcoPRHrkK7sHOh+Mm&K-aVaUeWTvZ&6JecajQ
G*fG8}{1hdEbS+#vN;+kW%7F01&)(wCtkSR+wfJkf_teQyWsf!67Vls6#gG_Cyo|?TC8I-m9erpNUlM|{W6wCEKE4pyD7QEI?X)*
DE9m!m0WUU^{?}Sp6p-PI&>=;}FJKmKpXuZ-ngADp`NvT$tIA;(G%&Kj=Qg^<cjy8Vzw0Px2O6s+DtiUFgG9NeKfzqd6D!C&zX51
t5C>30SLU{S1_LGyXu0Ox$8Iiokp+JL>g&FlUy%ytgIBD4QXSE*#ob=bgj=*8#-bEzu{bfmG5oVN9!tBr;06QSc{gxab%KYBPF`T
&gRC1#a6NQpO6v%X%=n@h1VFriIE&Gu{oGfB8Egu4zuHa{jENT_TH{`p8Cu#`QmD0>ag%*+h?eEmobB<?D>&$^2g*v>l8}fBc3w0
^>l~SiZ%#PVVVTbiL!w^~j+n$81=M9n<c<;W?Fjj^hCB0~ye(CEm)3S3b3NFjF2$@f@&-$hx{T<&q@qQGl<h|DYc-FPxeDLY!@yF
J6{dV&2NKIMD>h)tZ4sr(>b?5nKxqSc1D^EL>dn&vCQj1NnBf3F$ZuR;H%_|hK<=uIY?U)_&yTA^JLP_H~`K;G;j{oVE!TVvsW}-
yRg(&|r{WS3%AxoLel3yQt-{*yz$+XWR$P`Oq?^Os5d^><1sr@YAoxfIp=uULCBV_MZ;vLER5PIYF$?m^9QnT=m8MHFYr61-DxXk
tH6?arf<PwBtKYHExXFWa8bMU2zlBO9Wluz4O_gnhcgMKipPtBOIXcIz;VF=0SOXG+Vr6EF&u?QV~yv!4P6*ev31h)Tn&{v3Orre
7E?ywNz9S{X)(7o)xQM9|`D3IwH`cbh;!CaD<Owaj4rUzT0`U>MIJm5#i>R;=Q`2jmDYI$W-c)*X247%1G^CLGLP`~X-Nr4|7QFo
b+`C&N?D(6!ix3iJvN5{%p24jBw?D?<yA^Ua$KRQ-_erL=N*g-Ss+`gT_kB$tQ-x>1*q7bsUPH{U$G(S4B&@veF<6oxzC%&Vkz>k
hhcA1X(k&QqdGN@b@=toC&*ldCI19tRQIHOz^=toC|*=&LJ!^;G^at3)-4EoWrE9Z^C`a#H`vu$FDLeP(nolQxxeq`MMb-3rbvKQ
z_M|HS79P0<{xc+?HyOq5_KRPPR<>6RAAj()ljt@}?`q5FPC@Izt$n;9%CE}_W^rNHF%^QLBqcaDl2ah^J!F=gBJ>s}{zQB&@Dg`
=1!F=gBf#SG$zL;r(YJVc#g)m<_sy5FU&zJZLQ2skb{#7tvIx7FGK6t)7qF{RTqax)nUph{Y0d9D{z>e2-pHZY7=1a#3G{6nd7l=
YOPB8PYg89;MioNQC=L=*?vIh|ELYOZdCn3)m&lerx$MfQwXClSjRz!-cRvZ*7w9CYL+zN5xt>Ka=d0&Y*)IpN?cAq59^PGh2dO#
xjYwJ0Bq0BS;`VIQ>Qb3i{!+aZkanUD!uzcz3$#^b($xvU>{pEzv7LF<XnWqYFk}p_~=&QrVf49mv!tQn*ZL7(4+a?yaz0DTV7nM
HrMMGPy(YlnrEc~K{XN@kOD-hF9U}R5v#h1SFd{rK6dZB~RU=4(vEXF6xN7JjSEO+{O@!!|NKJgoJ>8pqt{M+VC<Ajd3eK_s5nFZ
LkJ#Ia#J?`Ebh<lCvOnJ*aS;<79@-+3A-OB1F%F*h?cWlkms_zXCh|iP(>|Nv&+G;TOHhu0Y!EE}%Q_4l%rxNY9^AOnnXaw6|e6Z
!WPFJ}SeTiS{LMjQ}R@qx-%b&6jnXGqoZLJ=5xv`}2B!AbRboLaRQjW7GPs3JpBju&jT=&iIw1entROjywZ>rxH1>4g%_QJx42<5
cQaip)62jhaLi`s2Xm0+9Q2)1XwfUTV09@mY6xVAiqyXz;!z1h8+d~oYKg)LE1UBep1?NU?9s?2EWSM#&6taU6xF1kBZSGZc#4Eh
->v-wylJzR`bv{?5n%^Wg0wcS=v4YsCgu+?(}Tc^h5W&4%$H43TCO$K!Lj%?~y9J@b$R!K;F)t))yIM3?$o&9xag2^QEwbIl`GmD
aLvZth~*%L(TX{i_F$Y<aEu*O067K{Ln4U8p<X5$m1Bg^k8+ieGPz?P7KE$1xQW{TS5Rw0P{qZ7pKbPnQD(($~M!X8GeHPZ4n5*G
`{4?d^<mHolj>YB}$DPi<zYfw#4rxqz9=+XI>_5BPzR#A*Q<e(Eu$j0-&x7qF>!FDzaZ1V%bHlaB&;CwD6O}4Hmc~c#jcl5&mKY!
7qFiKk9ZP~gTtbxBLS)1EEFr}nT856C&e;PX-)Q|4(7cghW<P8Xs!`9nnBongEL+NXN&B}3feH(pgUJ*04Z=9lTw-q^oZFvURK6w
DP9vba&2kJrGPmdukA%nOGy^No3LNlGdhQHRV3WJfVGaaGs*OTI7!s*w+Fkl19pm!FO#cxE&Zx#Hz%eK}3u^rsdZksj*+xAx9q`U
jcQ>e|8AvN^%Bds6(=rCtQKQ6s9_{8<!2wk8V^N{cM#JMX%C+X|J0q6A4MgJ}tmGtPhTmZ3d&DcnLvyA%Jze}nA*aoz=+lKwXw(W
5VS$o{*GY}Wo=zIBUjqX;szEC4cOvn1NyB8@|R=3x8$QN8+%nfXd>kHhF#Nhg3oC#U7wUH^VFW@{n0@oMUs3_}!DIvr4g&K|g)Um
$Ky$D&}i}w1y;^O*ZZeUwnU*N{bPq@CAS2!-NFYsz~1g<acK`*W?(Mb>YFZ7@&zGMGRQ)p3_l<ob?;o$zoy^n2i|3dGJ;&K1tK04
K0NNpA3{)Im3ABFoD_n_m_2`0A)+`rI+gsfx#ju)?SsGZo}zr<VIzqt3YE$(0FeR|iw{>8e1<Kq4W-RK{M`xk5Mdv!8l!NK|r8e7
uZQJ){Gc9DKWyFQ=eVtvNij%~3%gSMBnVtvLs`Gx$Ywm?{)K_{1$VtvLMyWTdPed90IXVBQ886EX`px*nUsNe1SeD){SXRPhm7V9
%;`_K%m&v-82xLBWIE-Wj>`mAj#+9!@J-73yqVk9vh5+N>js1cjLP>COY(30fumq={+z7o@y2PF*|Hzbig96UXVo}OPvKlak2j~+
u0UM;%tCaUvn7=~jihg5#o%yP4(+vhnAP$GRtmk@8%>GVFLVw76MBD-
bN`-YRu+CUbw)}$u8)zG){A&BuAqGEjZXvlKgPLKYBv|nv{to{*xQ!k<SZfTuHWaj?yj-bbM3%$07j%lpv&UU6hzx6w<dvf!LK`Z
IOtf6Ms5>?DvZ;cUy!dnnpp=NycVlh6QI{)#mR&h;8vO+jXxmD*Ou?e~IHT5<qZJL{`oP4?xt5riOOI|V=rHD|@R0okIs>F&9{2^
Q$_n+iy)k{<$$7>f^L1ZU3ti>p7-1X@TC5td>!alcAuKdPo@F~i3^69CJs@d0aQPo=^=k_J-TV8UW6?)jU2%Hk5{eHAG$b$&$+GE
O<&GTE=C_@^W6}7_U-j*esMt2i5$gh&QI(Tg_C!|5hg|!0HO`}sdQ8lXtGuhZ@mf$64ggN-k>=W%5%R4Puq1kKp^MbR@F{p>;Y2%
my)l1xYzbAUmREr|5vWY!jN_R!kTl7*D+RS!O>a?tfj>W$5?8ZndTXOANyf%~_+N}NpYjp+t#t)L8mK<#Ob{6~m-f-G@$Vc$$aLa
S%nL1BB8)ei%hvKM;WjPaT=IE?^Oi3>*ici(fjVegD51<mm(nBUkbI4=X)dV36XdPg+{jGFfutmE4L*yQT*Ftlu2}%lU;a<{tbG1
G7ayY@u9sl{ftvg32!Vi3!&8wZ;>w5ReTgr=O6q%f}{W5KrO(m%qU)U{?q@=d%;I99GEYLku>gj&0JfODr)rd7VKYDMH`$VjOuOo
~hENk%EL!H`J&-TC?KQ>~;w<+BxOO4DgVxQ~(R+79s;FFNqu5&gK9*q(%7(7VptHH(M$E`h{NlvaQG`yj+?a;b={ofXBr8Ul$ey%
#)|GmWy8~^0cm{S+c5{=f5`}DS8b0zKJ-<oH^4x7ilV6C{1(b|ks;nCoxldrH(e}0c=ALfJ4y6{8m<e~JFFf9Pn=s}a3wB7mNw;R
6H@|K5F(h2mq-4}z<o%?hz=@2pl`eGAyfRb+Tu-JHqzKX8)W!5Muv$pfI#YX;7+NUGqGyDhRGjbaxb?S_tm4`dPE8lcK{e<rG=jM
s|$Llw5qI)<m4X<x9SvGwpJ@5|Hne7>xwRO`r+C^s<X6?`=X6>cj)=inY_$va~r@Vymd1_((=3dv+Zfq$BtY`nh^}|@>`Vq1RB-H
5r7hFGFBV0d1Him%O!Wz^M*A~|=?S|9{H~~JPewY)ue$Am#LcqFDC9WUF8rRR;Vygkvh>+p>;Tqxkd0T9*gxbOy)DPDd*RMG=xCu
A`KB0b?6Hvcc-n{oKG@)1KXyE?Cy@LC1d0sXFJ;pP`{fB!D_uuk7TM~K`)}a4zZ{q%&_x@l5^fdT{{=+?u`|o|VjS_k#*bw(0?iJ
jBF24gP=&_q4aR1>R!~N&-`yqnfgf-|t+?%-n-dE>vpr^qn^dIhN=)Y=}vXmr2>o(V7{lr>_^>ZJ4C<PiB%*FbNH4^LRKK4rl+6r
r+pIBS5ekw~@1ZXn&1pUOCjP)~EcV7!=9bbX<6KfsTPc2>$0U8;hf%Ow>B-T$Y-c=H`71lsMv9@CU4AxyO08Iv;pr2TiK|i$;3L3
?S2J1<>M>tAE7j{Ydr+Y|*E(Vgy$dQt0`$7p}mn~WSnDD$1qvfg28tN%ec}}<5R(jkNwZcubkM?$rf49?;Lj{2YdXT&50merw=}|
O_HIQzoRfKV_N5hxC_`8QL1cx3@Bjr8+!qcozJ^dWq=R2`p{r}n|XoAgV*8dx4nFYkbHW6~hW<SZ;;5aH36Q`cV#KF1!*9Pa-UE$
rdjvm*drVHHuCf$wb8<??XYQnG?N@Mh0v6x-RVylXXJb}CAQ1u-CguLB@Axb`P5Nic}OY|kwN%V*>&Y_=%j(c9>lvCJ7%?6vqe6Y
D=1vY719H&VLani~mPGfh7gKaF-jLl0HV*_z~SO=9%oClqlI5;;8HIp0I;M`IgCmMdEk&Y4f{IqVwF)@9y7_#7^G{jGMP}Hn{Szx
AG>06R@u_q-R((r5OttZtpA&#>5fQk`?2=(d(GPkM*L@jjMlcp7o*d`(dYzP_HOd16?Jw-UqkPi?i^aI2>IRoNgn_@O&6Qjx4;5g
6BnK=7(nK(GNVm6Z-*x=l*r+5_b>8i{uprqRVu733MR~;eiwtj?YUQI<(gLcwyLYARfrr-?syL>lg(OHYt_`B4@w7|E2P0&q*)<r
I)#XTwPS>tJ4Y(q)GM)eGAj?V_0z#cfxMGJ_N`WWI+Qiy|X-0T^fC({@kh%;0RPJ-j?UdF`1xw+Xhxq%JNty4Z&(RVo{(lhA^J``
WcZ7>iZ-)_~r=_{SzoAMf(se5O<IC*<_IOg?RXVGPZ?xx0n1^Yqt-$@(5>i@M_Fac~zEdSp)tZ=ZvHtPh8&C}J44g7iM+&GPiLrI
x9IJf`W;M}gKBv||}ZcKfQdjBuhOnoTn|5YDs)3K&ZeQ=zPJYebrHvh$%sShRnzv_c+I@T2DmeP2;;(vL~^pCLWe|v%HA8ykB)j!
y#W6v@DgX47UQ>K5w=D)qb^bf@O|L-4c)3N7pZrv4ch5xHNjK1~Y{;yUs`er5nzw`~;bksyf-*B9cI?Cu9*!)+k7=5#n|6lrsZ8~
Zq<Yw@}@Su2J{7&(n`?ti~RmI}?(kSufm9gRqDpRa~zE~V^tX%ws)RQb6TQ1IhW+pLYuaumkq9h@w-$^dJczLGu9Oh{`Zii=d;AO
8J{|G;X_$N#%fBLmXfzVBAC;fCcpZ?5`dZ}YZ-|W`HC{hRi+r3FGXTj@BN<<egpQ@(!8fiN@ELXo`4dXpV257N7PVtFaOq?h8s<J
o_1)rKywW}MC5Zi=$?p}&TdaHT2l}e7Y)?&d|#Yk$B#vI`fWwjzyBxH}x`GH2H{|T^UeG<&iS!8VQv!c9f%U27D#?1Saba(pWxXA
oKhs3N6Dne!*nxXG_&$dZeyVHu2K6Wg$4NR#u$h{N8>HA^+&&#F{$whgO4#^g0b5bk5t78>+wd7j+*#4~iy578B92@EYwMDDC{u`
(9@46p{CP-1B!iAN^o<c4{kI3_iYwD*>OZX0KBMnK@PQ7iMk1b;Dt?u+QC=7pf6orxCt2-j0PhceQm$xyhTsEMp$L)yf69lMkp{{
cw;tgUE8cm#6Ol6G{wnyBg6bm4tt<u#HvL9bB*IKReXIW_{%iFW>rPQ>6?47HAjRhn&<WW-ppM|#9d+1iSBN0Fxw*n*z)B{=o)vV
YR<v#^qEj~0~9Mg`fyWLJUp!$w`yc#ORRXS@OZTYH*Mz@;VD|Fww8wC}LWcjM0+EvtIxexafb(9Pt+N-TET0%m#m#cl%FXXW6C=W
Pslsr$aVZ*KgLfC~lv4sj$q^kk@;}jrqO+89@q!p0(AO!3&5*y3`&$&AA_n~S-nu8DNOVhXtN4j~o71534>eVRmQ|OEdN-*0)^@(
@aJwplpF75KM#a~fV-6|5+RiBDR^QV3O{b@nhfys65>|PBE{Nk+Vsco$Nf@+#8E*pkC=}pLd#Rqwkp@-@gtO>57q%R9wOBV+gJc6
;&bi-mtaeyN`ze~&R8-7kcDW<ckU#&81O?vD<#EEP%owmR1n4EVppOD!_HfrikctVe#z<H}UeUpC7rpH$uJtEjI*^s}kFftEb`w9
Dr5Na%6;6w{FN*L^=I9|O^4%lbZLw7`@Ng8LH0Q+N&fIaRGTV-lR4;C<*Uk{wfuS=FYDuENydSEo>ghJ=R6_27l)YpEAHGst7?2j
#vxqw8ocJ--|6h`9dPsoGMg}=X99Lhk*VkkoQNW+2jwX;8rkIn-;SNF?|rh9DF$7LTjpdN*@mP}D^(){6kE%lIPzv79eT{#Zkqh~
a4q@*n+hlZVUo?sC*esNZ0&5hZ!lym5(xe(Ry)^FU<-j3Yu69;aj1z-Q)m-=K7v&Bx&6<!ZcKGTWTARCbLL;cgjD)~u|AHM`tudF
m#1gKKdKg$4BKMGLYuLM*rSp!;5Sp%aF8i7uHXr6hWkO8BYTLPo8PB>RN-pdw(P7pHaj=&V%O6&2^9j6>YCvbOk9oSntQPr#A<YS
*4;KY+FHO)rTfD@F|SG+=wIngh3WF8?~_3@B+Ck05{U~SUu_5+ak+-aiePbEeodl#H(YZCmOaLtu|PM=J3_2R#g^@M(Umg)%C!Ab
eU5#kw490vRJ_3)1y%4ScEKxqA&`?~NQ{X!b2mXc-90oC9;N9_RB3!JkD0M$i&K=qdbP>s^32faCP)zTj>I88SSH<&#Du4=3WuJ$
Yeu4d@}8Vg8lpw9q`dA&!iK|2xw1Xj!f^(O(KYVUK<2y{ZCadAvLs)<=xCxWZ!s~;Wl=rv1!sHSML#g6ufnX$M#D5-`iWPhh1_zr
Ml%Gp`U_Uw-(F`SS;10-%g$4FpqFi4E8!ARJyYe&^15Kz4-?}+M_T0r%4*JvxK(6SFZsqf~%)ol&!73#|Q{RS%ZGcLIfs=dI^C+9
Q^6hKd-z1jzPA6`JUvpKGY&}rlA`Smb6th9Uc+B>b663>oz+(mlOwMtG#Jt*c#>Q-}m*N)A>ifP#D<_C<{D7mr{bYi9@A!}#!^;3
*a45|9}jVvkdj+*Zsy8})N-9gASOrg{66hw^&PE0v_fz#e;$C5B7K6f3N2VHweya53cH(1*m+Pn6r5+gCnv0VXr6@UU1zUZg`gbW
mbS34#M)TB>*V$ECxx+)g5t4TCEbs5w|imr1($!`$HDVU;DSx=kVm3)&DPti!$D;7)z19X%Jvtuz4LbOkX>P9>}5c1Xr#T=@_in-
jXqhg-Sz=~PPck=`F)hL;^A9P}-B_(ZF-|MHaPDJSwGEnlP*9sm%cZenzZfIBX%vjtVKjV69!&Er=IL;b4@#Ko0M*CD)A;+BH)jq
fa6Xt6_cU?f@aJE>`K4C^u7>S*Q?bB+R9!#qMdB<s${~e~4?vJVK#rqzd7Vlm2LHywFAMtcELrFkOl33&Sck$)#En->q07>lfU`d
ahT*<~!A0!8DQY8hbzo-6(EuKy;x4jVQ#(GZWQ+}*d6iGayI`bYXL#PjelSrR)qqI-2o1C|3E;*A@p#ADqtWRhxN@p7?9t!@jKA^
8PCC;hp&g#FEIa+`gQ+v=mB9$yAmF!`H10)Y^seaP)MYTDX<k+j7$SW;Y$}vp`(RK1V>!_A#?VRReRJBh&XDcfi9cy$~8)_MHthl
2&TRXY3oK3W{KUY)Ub0*dIv2HXfc+vV(eMqRM-BplO`@^u_e!kh83Mp&yiaE1ZaptODQC~Hb1j{_1Wnz1+@dZDW-4_Lx402xPemO
|9I*VGswdCAK{ZvO)qj^`*^YXJ)6RTdOVWY)8I4o72$NEbZQ75UR2=aF&aQ<P0f`a^Sa=fXz<VD1zR<Ypx_bGgSJGF#@^CL1z{hY
EwPt@}f;Fl-I_${ESm4KgSwLMzEEl`f7KC>bIGz!PpX1Dx>_^UW)Sg)u)&0LZ!g#4$9aQ@d#V}C&Y^?h<hMg_z8U0KVT;QVen`1}
J6x2WO#`JBz_WE3h&WL4G!evgzGzlJXT^Z>sX)kO-Dlf}v;rU?N56%@w5ROhS);9sU;t0vTDta4IS&r@HaxQ&tQndBPXv0A?TJF3
A07ZdL(QuRY6B28En3L_t?rniXDG$SwhLu$U-QaoL0NEE4E$N==7%2TWq9&6-P@>&cU2O2B>WV82;s3%;|86q&xi(J~2sy9W*)4i
oWU;5^eYY)G>=GNC|aw}r%ertH;9^*=z7m4ybf7-2Xc&m5i_*wUFH#b_gEWWM#<GU^OFzbL|n=nAIUg+wqEu^G!g{A$d?6dZ)Wnc
abH~q|+Zhgai=Y=?B^iDz5{DxBnim$I%T<&(S&#w7%xDwSDZAa~LRXAFg9iF$aP|<B_g;o9u$w}MG24NF!`&Ks&SDe&IsQPJmLQ^
k(cg|*)^9>_^&KY{yVTX@Xa9mRar&0cuI*#0%wyE4wBSmLx$Lrs&U(U~I{XFpd)C|IrTP0d%{Dz&=w2*M1xJG^J0=Uz!J$8J0lkY
fxfui=Q$x{B`hSbtiCQ;7gw9RVn{@^zdvR#7-nKK%=y89!imcGj4nvV@GxX-eV?{Zu@<ini6yPEPI>F16<30ap&KYP1$?c2Q8pnJ
o(<6lqR7D^nWJ=Qr?n$9fS`-s0@eye5L?xFqCLVB<J<7Z)+st$fzW?g%@muOmQU$3`&SKD!}m-MR(wC>abBeqAE5r2;sc7HeQ7bO
jz9MgDssefroRfO4L0ne`K@1dpNOVXkb>itN$JtMih(TLVTGuBq}CuP=T)#yAS7jOStva(BTVI|G>m{5C*?Q%+*8J77hHZ9-j0pU
&zd6Itj=#aG)IkuDk)bzT+cfI?_^~w5`o%eKFlk!SkSEOZiDn4!O#khTU=QO5vAMCQ}Ec!fiGbR1hm)B+RkTDrmLLs?0@4U@Toxc
P{juHI$IQyWl)KIIByiPz#L;gJZHrJDW^`NA8sw9oKRP~DUhbU>MxaZFa*+|1&;*u-JXzp!F+TUYS)j`tA?5cJ0nN^$D`cG&Y&aQ
Yt$QFK^?pt5sZ_w#@O2#7(PS0HbB`L`pGoKA|$#)t<CXz9uApbpvIR7cFspBC3O8%{`HCcMKe#Fs@aQ;E&`21M~;XF9Me`!zs2(z
UviY$>0;MaWw#;<p3MKs{I*8h%hINN9_B|Xs-;y<p$@m1ffA3^+1al?lZvgitHa>jSapOE4F^NWIVAb&%xue>?|Av<sD*Avcv{xd
%RB(^pe&QD1PB=EYte)+)3pb78``HS&;(9&%H;J32#+Tt}SzAPQHhCIN3=0J@9>$GjN0sjo*m!e8^sBEChMhN^>mSg_<{~R?5_#4
->QrRf)gBDSVLg4@MM$G@nRvSL>|F*BbXt-iQt%rWs3h1A8*0_JpzL@?C`p1qFXxgvtdQOP|#%7N$&ulRN2wBt(;Gg`K#^v2ZKf9
by+HDK`WuM3VZMy850Q^nVqNFZezi8~KOw$DZPi(^cH!Qhm4E*o@C{xf^xv0Uva@H5<pG6$pKl~Jz5a=I8?WoeF{4ScVCi6?7|B7
{S|E+&TNumFyD=Wz&bvp5o@<gCtp(3nbZ_0SKpkIp#PeiJ^v73l8HRxXe8|&XYUH}69E7Qnk5$a;KF~QLS{Zxvue%`Nt)e8DKhx>
v3Mf+EsF?%}&`g6h@>(9dX3;uxqeEIXd<TK}T&XmFpGeN&v^|5{pJ}^BU^y{{6H&<IKz%Hz1QxoW4>JO}c1;3wm0sZ4v4ATCs@vd
{IVv7doXV)yOpL4$Sngse;Poz_4i0fAGh{HnAUqubp-_(>R<3NA4HNv9AS~H`?8QZGF>zr8<<YXXOs<x19*R+=;+Hob4w2P8}uO}
o?!#aB^jD0;577zFI91`u7D=#3vD7LWQsZ4~cTZf5mH9XYs!roFd&^p;?KWAObVD1_2L^6?eoHd7)r;O!(uiR4ehOOm3kZmj9#T|
&clc{QVv_XDQd5Jhw!D^P1p?#hZW#mJ3k}97(%0ERuQ8qVwYpJVFl<jLVkQi~+Ym_Rxl0O^k6nW}D+}FZs!dJB`sUa0P!|oS-6*x
C!t35PL&@FWdJD)%9^O(G8y*P?tqe_H-c&}R*x1On6R>y5QUgEC2SG}xZqMMW9)qv*arGl68Qk4hqEh<;_Y(7oY84uUHul3N?Z?q
o?xwx^dh@<@Zgdc~=WwpRS@<s(`ctfQTsp>>(CyzM;p9t-<N(pD5tGG=hvKFb&s+qG7RB5?e^8hoc%8P9x+{b^>$YAy+C)r1+0lA
p66Xb7^F*`+r$tB>s-{?+FaE7D&x!TL>l!8U3%o#E(t_F-XgR|SR5*kd<BvvOCb9NPX*r*C6VD^*fDyma-X4xqi%wi04h9&EzG>&
PR%F`j{RU8qDe>^hP5#DcYU}c*njJ~Nl!@tHCk@2i(LAhLr;#qgfyOhQlpXG%3&f)6RIOslOH?-Jm1`?49c5YD936mLot^ApOuXP
2~Hr6q%o%~0tI6YIgj=>^r<6(z87r!tFBGgxjlf3C#b;yq$Z#9;4)hMF#x(S19Z0|YGp1|e)8m%Ey7!{6cGU}Sz_4>;Zjf!z^-Ji
vEp0h{55&7_kc8)G{@3c~NOm(;`AsfXjo@An(G_#TOIsYhUtm+vtw?Id)AZv%m*D5=W1Ntj^L<CNB$<|q^m#5Eh9dh!9vB3qlUpI
kk?Gl5q(fW(8O|dJhEVOnEzIfeDL@cY)_srY1te|L>srjtA>Z%p30n~Sk(?*-9OFc&VTD+THvfg8&7w^Tng*S|ES?0FbXx^e8RJq
!Sn#^so?f=XlVLpA^$FL0^`F!`zw^;`4?dH=4o?u<7&9tSY>SjW=Vr|R=vvF5Vp8jE%hF2V@T*)V78zOcQ177&N*tfFhS?g8(t}o
4dnCLD)zj2a_o8soT9p65_UuN=dML|zN;njjKGiQ-QG?&{R?EgJ*wC&QyGd}~SS}ivkLP<+nFMRNiLVYMvuP9$b@r1SChO?Yz?Fb
L5Zf+JVeMeH#&Na2p-rFwbhzA&M^_o@T@@egDD){!<H-yYfVJp0%JQzvd3mxWnF*k6>$JTZHkq=Dny|*Ld>l5A@4qY7cxpdO<g<L
(=k?r(#!OHfwNWQdpD<?Ey>j%G_eR&Ug9RBk&@yAz6gB)5ec|F{cT*p8Cj*u-4mI{(T_>>be!*sh%lyr9$C0+PH;Wy)rsU5NDrSX
{DeZ_ANNX(9ey9!gtn+|aaXOxuGUP4I~4x@~{OXgkWj`<xfe+s$$A^K}2ysdn3)R)O+$wo>#5y2TK={v5ia2jXDGUf~$2ehucst0
HHBIu{i8r>gn!<n-irF~jk@e(kbC4M{$^&uL+&0;XijM@>N+61}y^qtG0q*?C?8Iz0h{_k)?24^@Cz<WI7O=%Xjl{v$Qq9fr~f5F
+My>wbnzoVpw&ogJQ>}IzqDi1I_oFq_&25c5Tv1Tyqzi_2=N*Qn|r(qI$P?h?(Nyu>Na`?wEwmxvMN5Q=EP1KB(=op5BilOHgPQ4
D?&HWiQ<GNcDc}Sn(ZfW7Hxwq4R^PQ_y--n!>QdTvS;rxMz`im{U0hjt-xIhfijQq3W6T_v4SFM((%mxk~whHLuE)Us$D~;jcq0)
CNh6Dh2N7<@P!YjfIB3c>l#tq%Ka_48@{6uw?YP<QBxP@wl^OSVO+QBuT1)=pDS|6!=s!LUj7MKk+2s*0(4H==*64+~ACzo>>4Qa
5P={K1T+S5ezS4RtsdCe4~J#&;HzP+nKv#!bO$axh@nm#%+nq^y*Fj`XyT5z8|f}C4WS8Zv>Xu-
jhh`_Zipdl}FM;g0#ieQJb84W3`OPYB{@lSiW73QOwDl%O&8SNP{u=5;>1)6oaUWf8y_s_epWHc*#tn+Lg%PzCT<C89nH-FwL4%C
Ylf0@IRya|aBZ+~AXUNcx%60)#KyeIFXWLl2`$*TpHp6i!ddp;3Q_jEn-+G{}FPCh)?-$SV_y?Fs7LK*c|6$m}5HvaK#cmnA~yv@
GH-N$>}#IHG{R0_K{xYT8}9$~#I@bcYHRjH$unS$3Sf|IGd#r{P3C@b`J`D<;~QsJI!_|MU8*5-yu#4lBg>KNyJ!+!Y-g)P^iQ>H
-ewNh0phqxP+HH5hNHyfes`s;-V#fq$r1`h(;iR!JIjIF08*k&uREyNwkacW`W4nPpMwiU;PoV~k@Q!qJmn;>U<KF&FUt;@r4^~j
GJ9pmPf4<59)bvSjK1#unO8f+#m<m}X<_F9DuSkX#|yHe@IVdBDh_n>f358@s9HXGvl3+1{@T)@iL!prxQ_J&rBv#TIk-
Vx_==WoNo*1HSfjBPQ_kTcjq+>so>8OOyq!+9Yt<UCOgIOCi#&VUu<T-`GL-
xr%Uu|`?4^#2qf)UD?o1wyr|CuwEl?>e~<8%<7X9BMJt%4HeWinLOCpS9X<V8#h5)EFCRz1PbAw-
IG5I#AQC-i`=YrHT3u+|E8zyIkkXIDyfk`WT~Hy@l!%Dn<2Vk-
lzyYmG)+>#K{T*VLduZbT=D`>dr|q^qoIMkvvCq!J<Bd!t9(nE|##%5|$5+v*yy_2IYK(s8rwD-aWRI~(GLt8iS%c}MAjW+vyRdd
NAv66ZXy!S~;Jy$wwVA97rJ2%-1l)7c1Fa$4`qTeADy+0J2Jfp>)tOZ#|~_!@P&PDypy2?K7}4~`ifI;BtgPeSG}%{1dtM#%Mqyd
AdcEK2G$Vxi?w^WLF_Prs|41b*@8Mp2F|jm_?T%zI_YM2S|sLlyIftf+gq)EMH<)*Ir`Z}=KBgqGQDFMuyOvNz9N1-5?I`hI3?zZ
Qb6dmgrhxRmtwWhU;%KM*%F8pnm454^oTj>-A&6v)}*BhDHB1OUX*c%JZ5>lH%g{BKVYdS~8z!9RS5O~Z-oWt8+`(w5!{iy|jn*u
Pvm=KF(SPv6(C7Ogj}@iYs%Qf|JwAN;(+mPSJMH_en!Nz10J<%O&}@@vVbV5`Yr-K>O(>svEzjgQtpl>f<F@}O(Z<h>i+ZJx#a`@
**QfF=HRki(d_K`#(`k_=CRU>lWp(~Yq$4+Y!Khp{chy&7a($i$_j5SNhQxRA4LBq4j$mh-HYkn@=HIOoK_BYbh(Plq38b&LzXmN
*>gA8ZA2oBQnIGjSnjn;UyKmg>GQ3c3Pu;VTeKTsZF@dC0nrf3+55FC%0RlcY%=$C$W))!@O4)-zwmCS)zcJce|{Svb=_9BgePDe
0p&TZ}X047L#WY7pRz<6@lQybu?1j>-d^an2ZLzzTBK8GX16^D5@o=Vu*xrQR}kmBq*&>?eW1E8-{F%<u|0X>@YPiW`Y8j)V+&HQ
MR?6oyy8=a+@OL)V4O$qn-YUL8(MFlBfJz3|$1bm$w+S9!RPN?$Ge*|CoV<L4~_+XHW*kFYK7Bj6<1LR?A;eT3uUJ_0^NT*%q)8u
Ss)8TS$N0_1#Mv9cKJhOn`g(@{4bMc<jxT7FzB#t3v{A)BYi=muyG>+RH_>p5%k?0<u9gz5g!Vsr!aDzf&=xbYe3<VF+Fjmmm!HK
QA#byv+b#_9_$=V6_Enom}B)JZ>=vhiTMqZD)!+hUyr%>i48n`I9=iQ{6O1igZ|kn@mo&`F##)=AJh$XU1BMULd9@on))(RXo1id
-Bai4~hp=qx!<TqfRLG)f}QA1S#I@Imr!&<n|%@OVk}4UwmX=P=LBO*=db44-=0QR6jpl#sfgK}zdh7D8j||9#KC&NgEV${aC{ia
?XtF{qfe2SxL8m7|G|Dh2B;N1+u*mYVh$uz-C2@B6rxtN|*71o9~=2m130jcg-?+_ffqcR`4AnEYHfsmhj}#9K-Rm94SLP#(*2*P
le3E+@tY$<wx2apEm@JTu~kzF)*S`;{yC-a7wekmLNC6A$(+7%$kWbB0*cjgnr}?6ls{yuQnh-_B=!ehqcXe*Gh%Ff5QAQ2qw>C+
jSW8!kAH73}RCQ+2TJT20EE(U)TX<ShHsEG8E=%&#^TooQXBSH#=d=?Qs2i_}>0_TKHCKX(S>^9`ZQ)cAal$d4+X+FQw-FP;>r@e
f0>>DNhIgslEu0N6r=&X~P)1N&R5Ar#;<QjYQAsR17!0_?l8^lD4kl~wn2M^WEPVjHSdXIiRE4mBnVJdMQli^t5QdgujcKPcyBG^
%!H_SGI<zq0v+!PG_<$GhfpU+kH~)fzJvp)2&Lzd|=MPYWUS*UDe`Cyfc&fl#o2Sofe@>C~v&(6z7jb1ksHCUS8cUkLUPzmux6YF
y1Is)uQ8g8>`jFB2sT-j_psrhWx#T)!J^sGm_YQ$KvZ7zFsh`2ZgU3-H0`1OC`>Fn@aTJMt&n3HSr}pU|9NUD|l2^-y&YZ$mNQ&u
U)rcH9KOAL=)d>QCzA7dOoMF;=i97wR`vH|5Qv=}<qY|6FoSH$rw%vt*~Cxpp?xKh9yOlkFg=Kkz4C8E>(1xDof5WD#eM8}R4U{2
<3uy1*ac-%{dp-7S4vwwrt@dDR&B7i#COe~SeEVSe`0hIQa4tUGgH9rF{{&rl!mgZcq}2Bm->t{*<%DLvp9oDcXFRuBBb=PMvA1i
XI;A8i`*tw9^1tN*?ecI4oSbtyk>!mjK45xRQ)?FJcE)CIH4xcA=0{C!+jrP)G1sfKb>Hm0Xm+jyqG)&4TgR5E$7vV!w-b_)H>%b
#m-*+-+7=7!-MCu0~3PoqY^H4Lube<|adp(-I^%?7LCCTq>B!@5`D!ISK9We`FoRZipa|61Q3kI=+Yx4F3g`WFCx(0_nm4?f_B`w
#PTj1lk)_zC=4SPA^X{KWN(C!qhJe$am_w4wiS{qXtXvtldo`Nnz1{Pj0BXkgA4-xP7Qz6CPWFr%b`B!o_WgU`&k)VQ;Yk8HZoW0
>iT$dsH73wmT*^&9G*keFriI)8%jvi;`H%fo6nowPE~hy4w~vPCqiri84~9HBRTSGyo|Y>N3md|<Q#K9%P&KAgUQ&+}5i2kXn;bl
?~03-BvrHt-AU3+}&Zh8_FQ(4oEmFhBREgFXR2L7y^agFaz?;`({l^}USir*fQ~LO<`fGWEmf>uJ671U{cfpDdHXmUo(%^AWOywq
Ln~e?bmHFKywo_cjPs)7J{HzqG8UHQ<vUkMS973HWTy1$&79zMFR)@aN_c%pXb${FxpL@v(l!6VQL4pU{6Rw4wj7eqwzYV+8sH`U
3j2uoCnM>kIC`{so}l(0`!cJ@}yCxc@LeDe0(Ln4dG80Dq4?3_qFrX`RRQqoh#3feB3g@cB}503SFX;PW~k@WJN;{%8v@e+XGe{t
$P8Kfu4*>i8_^uP7DnFMng`FG2?V!}H;k9_SOy2hgXmdeA34AFzHJ>VtlReu91*l!AU^{lxmxPaEbN=nKp@XAaCatS?Oe_5O_eFY
^v&4%2^_pY&7wEX+^9N0k8hV1DBIz10T(K>dI}gbetD>xa+R-wyf<&IkSVxD5IWpAYm$p~Cv}pl3(@Ik*e-M|)ht3~~1Kr{bwSPK
f2NQ^haFuqBpj4J9qC;gZAI3ned?oRM5rJ(PGnnBlp?a))Q+%n;9u&)#~yR!mafqTX}%p)aiK4ZqMnZakHeb<V2k`K*~48qIRHFp
4~jvJ?kfSJsu+D%63^EiEqDF9R00%tlH4!7LZ`HT58rQL&v=QK!xN)xDwq4z*w%C$DlMh~4tjs-FCPR9E&><pRTm`r{hs{KGX()d
iJbRK99gp_9<N(;<__!t*BCqDNZY0>9UfSEaUS7W77~rPcNFF$G-9$Nk)A_IXveDP&<wDrdZbH_5M$Q&uI0*w^M9W(Ag=v3vRa@q
*Vvigyh8QFk=H@NO0fMVdq)KP&l*9rb`%Fh$w3#k?_+J%^l0XsJ6HCX(NbE)mn~jEeXBi#guxt5gHh<jo*@u>y%q^)G&`ZeZaXa;
^`o1tBe}Q9gtCroK)xYXgb7KH#%Rv|M$Tm`OCSN-7wi6`l6`uUCvy{!*Vpx}u}{TS@m;b9PtLg~WZ0D!a9T2WmgCSF`w<b@~g{e_
0DjS&KD!+53$%CHfWwYx~sl2A!&f>MrUN1hYmoehUJhj;#4qZR1h>%|s%f@oA8?HW085Qm!P|@lLB!T2~_m>qX7y{Gmo}t*_PTtZ
V96%Gr>q(LnTfDAZQn6im#avJ@-$5!y^`)4RM308UIop32qK7gnIABgJq+G;G#Pz&ezAf+jS7;Y~JcZe*|~0*D1rqq~)F3At9B(x
A`z-%O2$4tu-+YU?U!v`D5}OZBz*_nF%IYHtbwPFNcBWxry%3NxGD7Bid}UEeLxEKICe)z#1PgyvO~MG0;f`wwh+^jIs+Xi=qZ@W
&tb)X{2NVj#J=)lQ4bd%%Abzr-xwvVkuPn$PJf57%+jbP`oH5C#Q#tL3k&t<p5DxFaUabrt0s&E>Y%b3{J8m4dQd4ecP}R_vlaZV
N3|{OmM=ySFU4+?1E6Jx9Ns$`>Ye^1B_;{dMTFwfk+(=@oy?GCo+DS#{0)aLv)@RO6^;60HTZI<1*9b-0dc#$@XD(6YMW-GW{BJ+
9s{P(QnRfVus0mad}ot@|izyPj9Qk2S&=J9)>9<;vb&FnQ6{uTLjg9A2?|`g1}yjF6po>$kE~lJgNk>}T%EHQOv3O6?-M>ZeG%4z
9{Mx-MU@;M0OxUh|a0mzt?pn;f+e@&+0&=Zx;fDU{~yS9a##a~d#C5jL_>jBXmtH#=E9i;_2wX9<);9ACXEvKtdlgeP8m^ZnZo$E
wXmU0N(Eb4%x_9Yo&O`m#XWcW|qpg!G|%@Kt8ouirK9r{hY~T$|4xTQi`110gG9Q_{&=Bkvp-U@+#UPWKw$zYmN&Paj5y*C{mDMH
BaqO`c)&k$(CeQ*JZ3&hDdr?%U@-Mz48Y`nub!hkK@bJomR9p|_O%Qk#;Jf)+ILqG!0plHkla-9M3(v_#X8{g`Y`6|SMA58X#4N3
Mpov#A3JLRO+#sq!b7wWqxzSA)+Bqt{+a80K&LtopEu@fkhCGkmJesl?4!KJ*gzNE2T_KS32~S{raqb?lDm;3=Di^`@la7D~GKcW
tL`ALm=`r%s?!5h459=|MQGeH0L~qxQ9(ehfI3$E@`!e(=xd)*wmp$CNa2VDKF_<FoYDludy3<jPY;3-o4De2u$m2I~jgh;XRU;(
})Ro3iDcN69L4rbeIcD#D<)rdi7~t9wYhzSg%1WomnxGkhs<qHxK<wU=o^ydY)43?~M8a90A>)Y#A)m&!jz60!$I4A#S)N3Vez5w
e^0(c=#csJcJ7mZ{NF>hL<K?fJyJY}dh=X^!@KUzpnN{aC&MIMK`bm;P3>E-i%y)+P)mfT_?cXA}Z0Rih6tqQ#^$(<@2GEmlB}ZL
j^+kl9$(Kvh~=F+HY?o-h}Bb0jO9d_yd5{Zmg^F}<nPDhq<1-k<p-e__K_ljD7pW-
vW{+(0)Ndd2(8)0{uwu6l=xfR(sc)>%wm1U**jbQ4W{QC9anJ?cBtW1kA`mqTxwx!ISkFvzT$TDVk~>CKZ-oz_54uQBdzR4UKYK3
ipsn4TVdblF<b%-9Fwq^}y1c!jHksB)GZxMwXXUOP)-ZC4~AC(rPF=0DK0Fkqc${<lwF2)WQtMmmbMtpUO^_&sk=wO+K&^=K*P^(
UvXA1X4mdn@A9M`CBclZ4diCKD3PhL*%Swf%XkE45oW*GjHUIYxZo#IyVwd$xQpCe351-Ca}y)_8<oE9hZfo2=E+U_t-uhQ)Y&kB
On=2Tp%Avv&}}dv$7(i4P5o-)TD7Z-Sth7f&!b_^@ye2-(xOgkRN{j4o2wa}ZjuSpC~?l1jH1FR^L2qFAJ>zEIYyv5Og1DIBM4!S
~a>94(HOj#d3mcZ5#(sdT@|-G%G8?RyCW;W&h{Y7uhOYxld)-ft48=9@gRiP`&2g!gg<9sTBOVZWT3UOaaplLPF99N^a%z>h|@<8
ZgiW8yJFqU^7JB5KEs)502Gr`wzS(4Zw~$9JmfwJ9DgX7YIAimJU9=R5(2bo!~kj@w?hhM}!<69i`R{v@*(FoV51HN8oRCgT_I1;
3%BL>bRwa)4Su4hZSfw_fAL5q->}l>-oB@tXdAotI|k)>PXVF=DKD>Iq89v54inRbQGnD(+>&6e>s9<u4`mcK<0_nLbLw4Q(xtL)
x5mWSwZ8mRY%npv%E7fl*-y#R(BAEE%A&_IGkCLL&}O4OzWLU=)YymCW9R7QFZAz?Tg-5aYLNBlg=p%dJUQ#N?nVz&X(T^`|eo-w
D~vs6}+<N1WW^b=Khjs5bLK;H7gPx1g=VqbF!&?^t!?+yNV6RAkmOo%1WxyY!p+YV6L=o~!i}B1;NeJ6E2~*Hie^?CSO*&T`SIaD
+<h5n7Qjr@^Rl!cT-M4@2Wt_l+#E;4^#Ir{ld-LJrtaPZ+<SFJQlLcP3;^4x69h91z+)=HIWU4WFBS{xCwf_<~CwQipDqucK6z)M
&$He>c4_oqEl`Hg5CAt<{)kEgqwnYG>dt)cUV?=vFW&m~DvK_v#MZyb+;w_u(n5-EZr359#mpf<aL#W^d_Lymzx+N5A;L^!cy<oo
@L$n9bw>dm#seOz9`fgMHg^fc^Rj%S|o#c?Rv66&yPie&bx&U+T$nyLNmx<a(}#yy<7yfc9FnbO9XFA0ec2ZLeEWKb<w;n|@vmXv
YlpP6-M7ON?Ut0>0q4y6<w+!d4~+s0HMJkWUjr7N+eyyLN8%n$~h3s$RL9Xy@eLYf)jN;)ZJ8KsHV7{C)bK8=7X9B-9nHjBe+8k{
<A^+7hAiBkg@5viUl%dsdRLwvpKjoP@nk2M*PoLNR`Uzu;G3<U?t5m>huXkb`K%wMwxt7fBvl%f$|)m*mE?Arjx;M<mHU4<u~GZq
NDGE_jN(gFGi}`sOvU6GG#7-Tr-F)0SOUu=l;_kn5@!ia9NL%4>YHn!T05&AY0}T#cK%=2teq5IwCSdHJfq!U$okehI(6AaNQ(QM
7z6RBO>kcqjgDzJ;L0bmj^zE!|(qpL+IOy-b6WN^F*qn(|$XtaFz*e~}+oek!>awM-Fg_FCiHOZTw(+{wtKlW~a~b)@7#-iDvW*<
rh5*1cdy%RMXHTQ=%N5wXg_nbY2<?|Qu9h2pFLGAq_yW6+*i75&iXlO@uGQ><2aaE5BCe#8aRLP?)1yRnKU{aNJ*({lP@`{Ou6jT
fR(x^Rl?=J*ua7KzgyH)J*}l811t^>~9!)lJUbS}!<g&d-z_`u`~V>aeJ`@BMwwBrtS0h#&?Eil{K)wZQH|u~4xKJ8;JCx^@Q!c3
@#%0~HGu6#+#+T6$o5&i<XnzUKqp=ljpk=Rs!gz4nTCy=$F)W`>z>SXQOLvfR2y&#>&S)?6Drv%oIF@@YyHb<1;?(bob)>vamBbA
@w;SOggVC~rYc^pHtrDOZ(z|K93kr#WTHh+4qRjmKFdm_1a3XV#XDJ+tPqEv;$eDEKWNM@9%HsoeRH3oc^S@C{QgSEkl^S+$^!{^
YEE9@}Y-bIHhxu%IfcPd4XS=E%Z1&7aL_M#-xbl$?vAS`a+5pQO2DpD>!AQ^7?%K0`7Ep$S!xO+|9!Y}yz_)B<L1JTCKqS%lz-7(
6Sq;8+5lT`WZCil#B6>SniI5TWlad}h;LwXTB8W~(KM%MNPK<B~$VqIZbP{PxB7m*lwb{t_hIrwexASQ5~qee8}JMP;*q7ychMbB
wALZkRsLR8a{$`>=VJvVmubisll?W=@6nVM8`AR|XgZW)nSDDH<?~(BIa8XUi=oFb$sBu>OadwXTn%rE<Zmfv=#AluJgcE~IWXbu
}N8|6aS}h1PIvz98<)&tKvGRDTEm07^bl-Kta(9?|OfLWG7DL0i6<fzZn7o3T@CgyQFV<m~<e6%gz&czi<zq)X>C1D;WGcjE@0Ih
Q0@LN;%C&QUgG^PqMF0?gXsSq=@Dl}i%D;MuRLc;^PspbZBkNIpXp+wyn5J22;AkYWjWYHfVLj9P?BK1wp{KgeToOOIdS9~g)N%S
aSSX~!2%5uC?Ro9_^34QjK%Ze#^iK%Z>RGpK;(&vtzSo?#gm1@J7#eO3#|=8GaOV#wx~pRP%O*@yR>HG&yD@i#tTuSsLiU@mn;<0
!hND3(|&MyiJULoT?8qqhp;l6bv^&^6XoaM^^eF~lOZ4r=r0PcHLNoBbr|3a9`NOO7Q_0Xu3;Er4hK3pqvs&k(xk0NxGrX`IcL9<
E7%*@yRB<^eNnMS>VS`&GrU1UxHaEB;w^V@AQH$!KNv#*l(}LTO1>GwGM}lccxy-
IWF%m>7DwXh!IS@`<4}6VurfwY#Q$ZH`Kd5i%T$*g9reaa~W|IrDy+8)cK!PtOYe7A+FGimIEd-fbJx+T1uU&*pUStgezSuJ7%hw
#Kr#CdJnFiWY2fCw<Asr9PI!*z=8<mw0o`BLye3vzEwc^Ef@#bwrPYF=y+Dh}c5to%(roM$vi&dtH1m;#m0X>8dy#ML!dtsQGOa`
Qz(_Q`7tNjxjTujQs8#U>q3N+$76v;z*G~vw>gIWS3>KkKTQd6P|#Oqml9NeLjwC%h2!#_+Oorpyp&kGKkC#J*P+chUnQR=4{z2i
7n8hwBhtzPbGSm>Ns0h3y7Y*KRAEtni4(O!1>%_80dMYmYQ*Kou5GBA~IkLWFRi02mAp&5EropK7%d5*#&Vp|4<Q}+m>*-D3K7H)
5ToA%0?5MBdfTa>Sh7X?wU6yT;7xBle`ld$OXti-iaQ_7wCb!6I+l|umuHwZi3B>vFs&L(W?9J7PBe2@%e3q$t`d8&rLCOmKY0Xr
*z4+?y8}8?s668_R@A7C7gdKDB5%e@-mtGeSZyov3S8*_T=`#>N)PC$|*%iau^z7ObRD6&6LP=c*N<^x)D8C#@TWYBDN5U`M7St#
%Zy;5t{7hcsqN6&9*z9lswU|&-s-n22Qj3JU>=3WT5zn8723=2W67t-6?iZ{|OaOj6b*Eo7O75Msseq!%~DgDu-6vboz1`A;F7HD
_^g;dYzN`>`P=!FL8RnU(iz)%h_5zj@SY{m&`ali&qgno$EMTk-LbVN!6S`9Wsd?EaQBxXbE~^J}$q;#Z}ac#6@Jl7RW$cL=X4_d
LS-h3w#D!fU^{FID<XFc`xR2;jo3^{7A^<>(v>8^L$4xr?qu}GnPdj<MRH%hUA^dKrTQA@=o+XzCaJ;o!Ek$f-T9(-ccd&gZ4U0;
V1a}xsZYM5b2&(_oZE@?~*PX5FPqu&H7M}tmx47+p@#BZ_c=wz@9GaUvOV`4#HT*@9XiR(#S4skG0vSDnItrmVTk{+EvR>@+Wx?(
nSe-$Ci9wS5|*@%DKNMBsSLaXWS@-pXF)G-Bww>cv6H~d-nP{ZYHOnuln25e-b>}#2%&NXKb(VTzyuOR`Fl?ak?YfSNW$k|JA=<c
k^ekg{tJg{`B=&uQRd>wg}r(Uj3;mjmOOosySOH=5Kd8{~MtoHZC#q<H@;gQH%W&B;Pw%wYF(LGR*u<F)wyzs)<wN>6kf`yybB$+
f}yi5|$0@gwXoirri-*JL6~E_KLKMQ3~Rx;TiaO$79?~ke*|WWt{x7UPQk8trfus%~YkF{yqLg|Jk~$rrVv=I?f+8Mf{oMIgUm1D
!+HEz1O<3`fF-^yla!Y-!ig2Xx4t@)2cVchHadmS5Ex8!@cZAegLDW86dAJol;Hg68UqZW9ESV)0#m#f+x}6V@61<<a^qPPro}?a
q{3N$p5-CcwA%s<i;~<2FSOzd1B7_!^H*o_*tHnoVJ`*&fx=j1UxDE9P4$LD0yQ%0sklFpMDcP1b?s#`BLj*3mWGuGB#>4<X2Vlq
LSpD<oD+CRm%a-*a9)XF`gg~_)n=evgP!1agpp&a?T$vUk&`6o!yw9z-Piwh>P$O@(%nb{DgcFegd9QFNB}KL&8t+^Z%+Zz!dmQ>
g!K=;6JIaKlMYskox-5AJ5gXmV}>w;{Rnlpbz}~Gu{Wi*CrEw{)x{h<3Tn5<tN~I^XD=?sjolrziK+l_`mf9@@XS#y-0oinO`jXG
M?1epL{ryeUeZ3`6vHtz5EggKmX*LYtJhu{x5!lJmKe`d<OlbzW(I@ir@#mNqzlUFN4Rq_WZx<3*<?C{aKHI58>yZ{Ri;;FF&E)0
e`~JKl=mZi}3T$eggR=_4Q}}0X#{4{n@Voe^Ot6_BY7af9nhU;Xl>v3W1;G@lB;K*dLCtlTkWWv8NedJOaI9G+3ZI%G0Pm{qKwHb
mED6k+?PbhR)-Tln5Qh%@KSCS~@<=%Bb*UWQ}L?Pw+cqiZU0DHFI&3iOMX;_&i88-gu3P3SL^-&1qcOTJKP*9qOmCHM3^-jn~cOk
6<;5Sc~s)C}nGwD4eZaVAtR1fzg1RfV?{uz5D9T!o1xLSk{r=`uVG=q3;5_zm2*p`x{Zz6LhNDTzHhHW4+R-9u_RET<d+(dO^#Mw
4rZ{nmUKr<j|JEe)4uKWei@CvB@SyFFu8~49L6gemn6_g-n#68=p~T$;GE!{2(<dcp&vOQ*VZ4xilr0xATgmXl@<L<ZpkR#fC6%K
6^%RHyCg1?teP@8Z%KZU{Ml@SE*gx#`xG&q`D5s>D{-N<@Vq@hhV>FpXF~UIYs|CYf`j5_}S+dpSFH}W#A=#HSOlK!D2<`xU%!u7
i(BVG1D23HLKQaEt#!+V01(I%CMkiiyB@czxrt=cyrx7)wP%9?Zm&0wwBybc2~AT&zRrU{WQ(l%po=t<?Qbh{5`s7ERu=B-_;u|9
u}OmUXj_|U%7Z7bvijeca_?vB0l2@!c4X1RP|w8j`rxr>v#{2jt!Bd=|Zl)J})(4!_C2U2829N0^6fL>N>KI!!*s<`{kD3GuZpAF
J7-$nWw^$Ec4s&ZIK!crGH~Jx@4G4DfKJs{!yQ;vib7kic7giiq{~Q@|>W*L}#nYS{!DS`qjo0s3a6+e4I%_r|UZM1<d0c7i+GYo
<9Ijp8l$Urw&~$hnZeC9WmvVPQY~OXKqg02t%u@XdCU*Rg$&Uo8;PlG&=stjedK37(dVO_Vz`c@CJ=0_{kJ&s~5{|^+9MupFTGcT
6%NIbf{(<CxjMfbz>_gU-0k+d-I?zD`0zm(~Wx}rRL_$Z_v;D2K_6{KtF>)e_$`rAJ_}@GZ^%*Fk38}Kt*8iKLUgQItu(BPy_yB8
TgN7;QxRc@LxxD>1T_?81NBez{i*e_>3|KeDbXTpL{F8XOubMW6WD^OyidqLcUf~q3i|f-^znGP23T(mncs%9+QnwFU@+YLe+vz!
FtL{d|Z>^R#7eP-TMtf71ion$2HAz?+H(STtgvrPdKi1h~~`{&o&Q7L3{IT)9p-%ru~6(>e`NDY-=c|2F^{<H;McEpVX#1Sbcy06
Ofgn&t6TMA@`MQ!R-0@lOq|oX7A))Y_n#r?TEHP$eI~Aw*#+9-0aS&P3N($&h8wL)q$72I$U$|V;qA}xMp1IWZ|1BKR-Mi1)6?-=
yoPq*#5vWrb6|Vm0!kKi6;m%+^o#Ry>AC1WM!tlH9^=cm;Z8INyuN!^N=H-KZd+1YZ3|{aK1o)SZ##i<C=ys@M=$Ae39A;pPa~>E
Sd&yMiPtd;Y*Ahb?eRGYnO`n%c}RY>!B)jv4Vd}-(S5sw>OSqDB&p0Z4|>`%~_$T?v(z9Xpvh_)oGE`Dzrm;%E#_lbx_MUjE`Nk+
3U}D#ivEj%b&fHS!Wtj@`s%KL3geh<a9mD%h0*zYQcb}tI9GB9h@(Z9h$zxKDl%7{MqK`TK0Q1zw6&s=UOIq+4k^~?-Kive_m|uW
9-=eKxV%DrsjZXcfh^GzQO~dS?|O9-l}tKKh@hs*0TEI_e8;-c>?yPWYn!4O?BB=cDDDttS@F4zxUJ5+z#nj_kfb;xUelZu0@i^F
NB(}{u&OTF7JkAsS>t@r;eJ~ub@74j)_k7sVfSAFJ|#Sd!&zX(Q9IVs+!oJswVb}UK9Jnyoh~DPV7^1Vt<$y*q2%R&?NpRrX>C+r
X+qJn#8}cn8Y9XnZzIYnZ&=b7~)s($MOjNhbV&oA&THXmPhc9QWN|$O9=j%B?SK{HQ>*$eQ`5HQOlE>-~AHeyQfX)Gd97!^ykV`w
Fuo+rPXqMIzWI>PqCj#C`*Jpyhtl<%&l|sW%N7K5a)uoE2wgoIES(jYErLbEmO`CCZ?&4;hkx6zH>Wn%&l|s1s3tbr7=TxH?>(H_
8WfZFxwjIKN;rx?*-zt^SvfHSH=rB9K1Y}8*}TN{DG_<+U*)jeu3%4Bs@B^kE^)hR3~O+m(kOvHtnH}6=E4T=GHlR7@6MREnhPLR
%V^!;)}ZmiQhdEh@t2{OU8}4bx!_3)_no7|B@p1$veb`Q!goE|Gt3OCu44%lP|CsqapEcRgw5xwkGj!Rgw6|Xh{5I%&l|sWpuk5g
1<E;_-C6C{H-y;zg-Q%pNzS6PM)_o_h85<X-0_l<X83(vl&mo>*`yk8ybplqGG)@@2Cb>RtisxB@en&K7DgOYxO=3{WTK|pAmOVU
xbdM8^YssE9}uy$jdCM?e>7lOr$I<HBl-DUb%jvFb`j1`%E4No&7Z+iO^+HV3ycCJ#*#mX|>^xDLJ1#={`*y(zKs4ymmtUYXlBFu
%7c7bgHXBlI>otI_+LFq}<pvJ#gLwY+2N22uKcTnrL*-gt8!hg7y6-pfm0gNFvmykDZ7BA2_c&s&wG9r@*kjwcQ{hTnT>akAwBM+
d(JSv~S%kRj(OhU8nG!R(tO+Ec0jyu@~zhqRUy}=dDX1_jWtzjJpJqY#&W~Ia6%j+<W!R8$v+I4MFV36(D&z3;fg{2kZMyK&QG2B
-semZ=2Ez%Zv~!jdN%sH3=_AF35r!j&`GD;U%iQdx4HBkm{#Cap4WAsA4X#Y0Ag_m?J1(f7$Xm??9L{A3F_Y-sH@}AsQd%tad%K2
_MqeIrdU)8aP^ymyY#*Go++=Oa3?gy&q<pQF;IHvTRfEv8dO1fh#X+PDV}OdwRxJSJtE$Pq|%&*Ps9Bn9}sOF_tChbqnc?roLEqf
eL?qw(J_-mtb2*$=eim$g)Aph7Uy3N8Ae;WlhP4GmOvo^pQNl<_;)2{x7|EX^rr#Ylpgny|$ZKnjY8v%pN8j7a!#Mc2x||q;MIv7
-dqU1irlRCieCVolj-9zjTI2t-m8#e3k#~<*tyEryhjNZ;zzU<lRGe<09Nk8B!`kyKp{r)UcjmPZNS#N{o&eo-l!8Yr41gqR}kdk
*YR=W9BbSG8oM3Cd$ZquY1oQi4`B!coN;2daGK-o<xspCCn;32e~j4=~>7T-7!kGZOd<~OF*Wrn^Bbhp}JYq1o200bXBL?a>H%GF
y-#jBECI!U-2}rLUdfmtBPUT8L~|)MI&82YbNqr*^Texrae`j=wLdjpZa52e=VLYbUB?)$;<dtB#A=*>?Uvia>J^l&)eQ?-f~;Xt
E21HbIe`LdYc3fNv_UP&i8Ry(z2ph)Wj9bs(#&*?mGH&V7^C_j4S7F7$(~tbsSXv*G)>ky|+f`adZg_yx4T}x44=}mowMHBIjC9x
D>|gBy-f62%X;sPwy9aYQfY8`X(LMd^j0*d`3k<ulUbe^T)S#mK`7RRR2=G#`N5;(fyyE-N+_ZU9+eemc`x@8RbMf-yYLaSk<NXs
}=rZ*Noq5nfPYxmIK}RKZ^Kunu2yO_J){w8*R(T->|DHzxsCVi%aRB=i7CRUMBh{ml975dEe)7$;85|X8-hY`I+rAczA!>!X^CKo
M_LhUo0Ke*?E-wr|D7M=aLgQ-_cEKEY%6Wtke_u2J=IdqppPMAqjImsOYEp;F%q${T0O$%|@3fYGZvvKpn~xjJ4`lq&Uo1`)>~!K
>risJ2W-q_TVAx$!>;fw9fFgBl>9QgJXYv#;cjBrp3%mssg>>!F6f~^@O+8Y7axktq@s%g^4^{icDwyg7Q6#6%N*?)wV(_sRK0*)
GOSEzJ<24$Ai7%Gkjk2j);suW3oPzBJ%8U!Q#gIrl0Bzv8ImS__<3>KZp-KmwF`eB6MdwUkwHSsKDuCBJ^aup@yuR&_o`g{`Nnfb
-3bKWaY4ZEB*9p^QV}SYyF*>!kTw(QS3SGOm$=@EGwYMc+gj}Ug$vNY4+;VMf>+L|HaR`JoEi^pC_+MiQlF*tG4!b?7CJm5o1f=E
_hO$Sy@vumetg+zu)+zUY<gg>5tKo)#hbcg^!lk9x=!)g2u!Ot3PZEeH5DR+MU5z_E<1`Lfgfi>&KMbtbV=5`g^@RLZi*jy`ba;l
#^+@+|yeIeGOx;Y{Jwchl--u`3#$%8^vDIltE5KWPG(bS$AfLJm8Dp>^l{qPvVcx?s#!SjlU`;<oQn%dV5V#Grb#oOsni4@ZGP@K
*mc=$$Aox$n&g9c+yA5bs^fi-mJ0VhSO!u@qC6td+M)VU6?cCnWAR3_WCWF-A4J6<0rzXdDiwj_aa(6>|QzoN%F5b-bP`(8~LKE7
A6L@*`@YmzK#}G4}Cogf5U?+$<wjv2qf7{Hyvd?12d|NJ)SZ<%1Y+UQo1N6jLR@7;Vl$Crbesws2@{ceHI3tdl5(?lv{9i)(-yO0
xX+ke#2KXZk-dB<#=V+YtAqMKkI0)9!7!Ac{-3}?;Hh>hK4qsP@r=s*Q9k$l-%R{EG0xl{M>B>){j(y&SzO5N#;YF9(NMtOfv7EU
VGvx1F@SJAfjfq;OFuJuuiUs&$2+0y${uPy|{xvgS9XN14_FQ#NLI0h?>-+y1W3aAE^SJ^K>AIkh{~Uzj?l!-h}l1>v2f_yQ!fzO
wTI(U=oh5DgHH4C$^}=<Me^TVo{6Qy^`s+g=MMT#uN;fglBX<VL{KR=oKHxq#}7q8!E>z#qg2wpbye-sQ@gudyXavdbD1x{HnxmD
~(zhQMpolM0@|^N#0wHgZe06U1@@jpkt;EE@jkRbE;dFVXx(#s0)gFK2OFuSqD6bclv5FL$R;4o$Z^9nN_E4<gb6(f6`;enqCK~j
$Y<7(j>o|U0IS@5D_tPu~Xf!0~Wz9-YerP3fH6*`*ceF(q_}Kwl@83P0{rkDt%|KVp)aYPFF0mQ*X>3*!R4^GksJ2+Y<BAT&ga&u
i5^<cFbhalkTPQhcsdN=0jea&5N=V-y0E`*vc_=i&MX}BL9U2r%Tj5&Yv~nJ^Ah+zfr2d1NOB1uz14z-*G_>883t3=H0E;2<=bb#
kHlPC7#z3t+c%!Qt~OxtMAo&TJxwvv)fU><?UUI-<7ua*<+rcxjM?qvC#P9l&WMOr=+__H~J}TzYX5NU;g85Nc4nvA(z{9ke=?eg
sqN<x_ebcmyBtuy0!XVVo$tOG24;;afEgifA{_&Vq1}5ndNA!Nd_{$i^#gtK;#jk)uH^oU*Dq#N^Jc27k311i@O_9bzRt2$%vlmW
;B0~xG}fR$=}efuQ*da$?!|nG}B9c7j2OIUC1<18nD?XQFvd3l8nR69fz>D?e*iHn5-Y6i9CA_!>vEf{BE%7&+^X>eN%e-&Po3<I
9ngc-zRxF1EH&ue;iNDYr-RAUn8>4D<|^s!N#NQvREkF1WmlQBBzsnQ34}+CEZ>4%sE?EvXnh+JHiJ<%yJ~-mprnLWkepKl}8=C&
hLtEiDm0N`(Eba8}pfxFVDU?7@^hC#otHFj&I40xphvyX<_s4?9GB>XnqsE{rZ=@%_C@a$7fjfG3DrhwQRjQ(`QP&yHav8?xZK{y
9<dtLW2~46^`HDg!fiAUD0WeuTfU|E?=+9yz(1t4=H6Uvk&^@x5vw1MaJKhWIbC?<mtT4p3+k<7qUc%-M3kBCNa`p`s>U9xD$D&r
Si^S^2*I$eNAGtVUgqvo9xWYV>Spy+CO(;9Qy~&pS?$0UA^+?9XkKexnk+B=-&{UkN0N9=)S!SE|bm8R!48!HB&$r-bfkE-XonWe
(thJGMY{5_GtqZswF?%T;j0nh#{1`oq&?R)6#|ggYM8Sldnls^>5QSY`u8pE~}_;_f71`_57u6yTIP+Xs=wCxXERUSF&v>!kg`qy
R1$p{cy`)ZEm*m==|9;1ytUMA#=*3!n5k1&-r-wu=S=@0~JOadKvN$F^)G<u&kXRcM(E!%1<XvF59%K{*Uh`_Tfu!WCcmHx5b6-*
MDcaY+Wl#F*fW7^I2qZ=Tr=Pwpv~EtpZ<uVM-p8c_NdpeqPw_R5x3l(mtWT)0D!UU%OTLr%F8zDAid%0?Ffl=j&yr8i|{Fy?JQ<!
T<Ts8wCd)=Qe*>DljS;(Oe{Td^d(X{&&7!#@CV>99(mVJ(sO?c$%@fve%du>JD|hxzl(}smJrlV=_-<l3bomYL-{4s$J09>A;8EK
flhj5scKNE&o~KRJ48tc}(VsjG}qyFWyN?9?|jB%Na{9TKs6U!PK?Mon<R*H?ob4JSOu*W^L(`T1vjO=GTv2>-KIKR_XNt%aUHU?
r8e;nTug8c}(VsjHg|p!?HDH+61BB+No`Nd$ias5lgmwDv0<MdN{+CJSOu*hG!GIE99nAtd#x~8%mxbo8>S?&_lN2xMR?-1@y%=P
ag-_zbs~XK^~KNBD1^bpteW-#mjRgCGTzDI_A_*xEO(CmlX1t%oCZV<BL*$Ex@wd#bk!8emV#`UAK_O-1BrG!wiiJeH=8_gZy>n?
P9X}a}`*>FDH-5Jdr8s=)iIfc6CVsTdrHc!~6e!7z24s=84Szum1mE|NnpSG2?qAhrmy(6Wye{j<u6+nLbE*2hFeliP?5Un)c6y`
ky5MU!~_eev_V_`Z(0;foT}`)FyYw-0&Ju?Ea|>6shsA5%N~uI^Xg(mc2iE_`UasCtZV%+}(s_E#FL4A+%!i!m67!Nv}G3Ct0OOQ
S#<yl>D*eq4ql4f{sc$J07y_+9}6bXr}x<WB2Q}?N)*Q1Oa<^H?4n?q^SO+rdEfYcXB+|MbS+__B|<#Dec<HBVSw1?W5#h0*SpX=
6y|*UcJhUDCg`Q*kbBW{OmLQOD`;I8$CII^V8IS>H@OX@^+u$l>G4fw$a`nIzNQ9fN($8ChQp~C1(5biAuoX%9pw9!9V;twSG-ia
AvUTedGx{_qAP{2D<;8m{YzoQxHF))rKu;k_4WJ4i=W8c`B#sJ%wZZ9EI++)@_uQS=ScOHG-=QLZhmbx+K0vVaxxe8ekmm-9(W2b
fqTVL`1*Plp+%gAK{)ti<}NWxqZW{`m*-go;_hVq7usj-T7&}Gyk)f7ZBcry)vZ4OjO3MMd->GO3wNDB@oL9E;nnom`8L-vU-)79
))FqOW({3<|GD6KBDq%j$sr(ZDpn|3Uv0iIwZP^cNl8u_~*y@?D^YYP*q%p&_jXuKg0P2bRHu$T5ot+d(Pm8|F$S#9vW{zS<01}1
JP47&VW!5J>Q_Cg{V32uI4d4QhQvxHb>343i6oe%Jl{_{yk$q%u^ZHaQkA^y{)d|d2|hZoIfT6AwkuJRL<TDZx-$P*t<5(UH&#Fr
`+=h=Vv#;V+rBJA=@W~k6sAPJo1&l_s#@P#G9-Zl00N;Oe|(Prg&K7xYw3{06bj<Vv58NUT4NnLrPPg>Y?#c489msb5ImBMHqvI>
&C!`_G51}nMUZMuC&C2>869{*o_1+1{2;Dx*c`QkjHeOMl-W3c41>GiaDr>L1WMb7Bg=&=YRX04a4~)_H%|#CTXaEnO(`*8>vr|k
i0up?-0*)bQH#a;{5!x9-2CkdJsQ>dZ-a>H4rXE=#)B<#8qs|A7Feh6S(vgUBe^~0>gZR7WWi3=RKwq1dxYrx;l!)P^XVE3^qiwQ
RFcx48#EXt>Lu;+)(e2^$3+RFKZt1O&GGzgm;J@Y&d3k$8h_?@W6lbuA{fnT6|ZNuIKETX&2DM&m_JvUnKdZ`mN*qe5mcBAo+_a?
d<sIg|<4!naf`S&rd;cDKwj>n(0`i8RN&{Qb1qO5j-R5m$hlgnflv;!*dQ&G9(Z2c(@LsEW8VId8nfv@<|Mb=sNus`W+KZbNN#;y
D-W71%5mm{~UHFx9^u$%@DraGp^C4A>$f@n6o#gcBO{!%tu&PIn%Mj&nkD$&z5f}IjO(CrVFbgIz*Ir^yca>I5W<i@cL1f``WiT9
#%gma=bnyx?N7{VS+CHIYK(~;r?7bh^b#%5_^p<yv`3B#7a}Hj;`UbfAhYL&Abq$>w5~h`n#ZWHjo%PnMBflcy^^T#qGOY9-}7pJ
|<)Wi`j)#ojGUkruXnF(kHO&yv5rb-Wh!>&QC?^fi0wee(81VJSCqT@ct;*KmA-&lSp4WYP5YhLW5gi8P}ICnBVj!v7fh~<bm$`R
)$erKU*yvQ%mw*SDC5VQ&{Dm;=%R7tp+nK;gT^wLZ?yu*13wg{^_R}sV8~ZAucrAQyBlLNW<-mGk@VtV#r<oC@aw2^N5EPXD>A=E
sym1*tJKE;Mz901?Q*fSku!XpW6zgfsg#9%?@{v20ffDUG`Ka?YSyey3llov}oM{>E}9?)P7{1bmxKdp;p(e*o)?q2!u}d8L*ptT
g3Y3x;}SyVVTiXggW0PE94Cn%R(Afj@6r<&CHH_>W|R-FDq%|;K&Yn^AS2@f>05AO;=?6%0+0{Yf3(l@Aawv6-V~wuDY_f?YRQ@(
%&oDeN0R%=6u@3-ZH&Vla)v(_`2u8o((IbYl${fA6GY)-0d5*MJtI1f3FTpWpD3Va2_mY&nky&^<Q^NyYPBWb<<z5>X-An*e&|my
mjp9W3maXJl5ac@1`GI&aK>VcWXt-U(O!ryZ^<mQY@RiX7#(kE_tGgxo7ujd9{uM)F=2~DTP7Zvc<tfL(}UKuWwAPLgxhOdcAg7Z
Hl_5s+hkw|GJgdZh7s9Fbf>1ZO((04x+o_V*U(gZe`Rop<Yr5+FCHCw7TWj7*1RNoV+wF0}rNknq$jGu!8fz=+2Lkt#3WjFDjdtx
9HlvuJ8Ot_hauT3hfrDdU~Dv)EicIxNaVBuWP$c+zKT>Sn)+C5btnz6<hf>n@Gv`x>+1@{~(KcgTJB_eT|WVHyT?CUt8bJ>_J<Z{
Vl%P;xnVeBd9{`Y4E`Ns5IVCjj^WOv_^cvwG|~m=NVYZLDQKu-X$To(jK+I9eAMa464+;w(jZ8X~VK9mM!_<!7o)sdb5dG#(5BJ9
W5}<SWuH>k;bo~rOq}MJ{Ctyhi7b^e5~x4R_OyPemXOQ)VZvZTiI^4PX9o-geg$u=uR@WO>1i&sCJ3o3bq6obRt6#eFVJ}%%jq%z
Jd&GJ~lEMZ&K(eK`z(}9ijB-KAJ)e<juezPz*l953s7m`RE6Rl^*yYGmy6zaVtE&hJI}TZ95o0rmvuxfYTORzMR)x10Hzr$5FOTC
8nGQ2npG?dr)*t`H`;SA#{uHm(xonugmL$kk&v}+8E5(%Tga*!^&<ALOU5-W+z_EHt!TI!~C-NVl><rp|yIr1@A;(!n;^)YYZLHb
KX8tr7c3{tmHPjBg#iZSc_wj9~#CC<)@pmwS&lt3%<-+jK>WtD|kfPP&7vmA0gGCZI+ODFc)otZ~72$9vmx+7LY7JexBzy<R{wtn
3iM?^7A~uAwRL@>+}R2$j|SrhWzmOA_GAb@^e$$ke^!Yf=L!2KiBjP`H`>@lFUJVuIU@{W6)`6l5NP(O>IMdwp%Ud5r#m1erGl0N
7eJkNKz$GKj9A>>c{Ag*Ev#IP(R@h8|nwk4ptEMLj7bMX{ev}=qn<Ohx!RBYp9=Aln#?Bf%@^&H`LE(Mu13VLH+pY8|vo`Zh=WPL
j44lHPjC!pJGWW80shENJIUsTgmn(6RyAI@f!Nua`wi8bUx^BdAx@H)<4Is73nU}-`Fnrzy3CAnwCd867)Cm=Z5}ffzJs@7lZ!hp
lj%FRVY$RIv?~m2VFydJG)P)C*2bIoA`4>f4kwHmqt1)^f%Ve|MfSMZY}ad`YfC+J=0@>RGM;J>h8Enddd8dwC?FPseOu1=!;&Tr
Qe-Tg-(+gg~5Hz`;7=)^F-+C!t%Pesh;sZGr0S{fr$vUX-n?-iYCMVjb#J<iEK+<EqiA8vJ=+R>=(r5>R-ko)P$ko3$7{l1eWJlm
pbAb`J!Ny`3#|A_F@;VbG1fjVL%u55|>RimJLWCvS0X(^={n;dVgx)emWmU$)^p*vL=|{Vd>dTZ_MU_bof_<<Ud3QuEY<kLC9ghd
frcMpx^m0EaPN1M1t%nr%Q^RCBMtxJB{`UO1)f*Ws)XQi`JK|74^XBDzhdo5;t+@@}TgeElS3mEksDcUS!K2Z8W&~?l)%dN$t)4T
3@z8-2*olbF#0KKz5YVP|3~`TPsd4B?rAbmer`VcKY8tEgjnlT7D=9PcHCtpMKyni-9@BwZyGpg>MIh<~dp}-LcF}thM9YaI*J;K
{ndIBi=|Kz}+p5T89`aN;-G$;j*FESKfK%4K=b(uHDY}qWDHD&A00=y1}yqh3xrgvZe$-*AHYH(sDy<$FIB*)Eg?nn3G*y1+vlpu
h2$%D&q7$`3Lll6Av*=NAc8cdW=OIt<bQwsvkWuJb*o;2bRMdsTMR{A$ZQ--F!9vK4hHuGCduQVK~_Z<{<kIy%eWXRZJK4Z&3ujM
i^n7S<~Kg1#=G{L4EZ%sBD8BwxPb#p~{KY$#7O>oA68A9Z#axvX6wCU6w1DaC8LS<Z-es3?Taty#b|C78Iv9sSfla)X%UJ?pD~gJ
VN_|*H?SIW^ny$JR&x4^Vo|*LS1Vy%dNWaT@Xs78_V7l5ZNKrd3JIy%f5l^T~ab#Th+^%JzU|D?96TU?kfuIW?X4p_oV)9kag^AG
k*R1rdaRel-n)X;}&Wx`^!LNFEfqxh8RHaNfqD=n8jB%;G6oJ!*^>|1HLC!fG^~N$P#@2G624SgRQy&-?bFr3z#*b8}JRGIeZ_W2
7K32fG^~N$P#@2G624iH=>u|J8vEE7dTn;wt>G>2Xp-0nA^bLdFz0`z;z-^_<JlB_zOInSk}Pb7JA?>a57fcz~3pD<F7qx;BN~(@
E5pFWC?$dr2>DUE{I;jUrzz_2dH^U-q0VQgOUEAnbOc7JO$7npqCI?(jU$iK!1QbK9kYVAC_4|e}J0LS2Xm8QI1@HSVA}Shh^5#A
E1{IS<)ZQ7C?W1zC-kq{$QMNzba(zjQ!Gqf47j<9i1W-{L@R?B<g^4X^S_~-gkwer_OB(?c>J_Tm8nYx$6gnrd&m6>TOEi^UcJ0g
A*xv<r<cbZJ}L1ze~x*W3TkZvW7Wn1k9}rtohoo7t3I;txI3MWG_P7*#fBfx_fR%A(lNk?&r$A#k=R1UlV+Nt}W<1J}s|d&h;3~{
r+{6*RXfi4%quSqqW5l&EYK1wsxK3UK=0SLbq9nWm<upy}I@*x;ingWcAf23DMIjxlk)-?;H9R4LTB6vT`8IwetB?IYcwLsb|~L7
jdtZQ(*4}zt=_978l)v`gN{OQ5&KnJ#80^{dPv;>b|$d*Vk_RjX|S(9BYv@{#3Kk3Rm|TU%tN1(`^hoa}VZ*e+qK2wiuQZ)bEK|i
kcS>d#hd_K?lwAbBFgD?fuSbbLw`VzENG9M3)V9p8KFJi^;h5_|xA$Eu$a(IA%T6d1tq_EXL#7Q+_aK(S8y>Xzt=Ryw{n`cUFu1V
edPu!KyK?nO1MDpX6OOThnfyi@tlUHk2naDd)LXZ4hMW^66^9D<_HInO<aKt#_?js?E^37+|hl`4#aPSD*5?)}381o5j6_z0o{5a
#F_Bb)+lB$F(Dif9jqEEa!JLOi<oM-G5IuDy4R+-RfN1uhYGvCn$U3?!ON!OR2dcm^-GIV<+Vy<BqhY>bN$+9`@$)dg&QnHI=I!$
6V65iVxSWv3*JR!|Rm~sM&^a`jp`Xx~THC=wwJl>y_P^*@k<DQ-)v+bME>(Jceh^<Z4e+mo&dru=g5OP91{g$+ok0n&CBzDi3?~6
2&tg*e2MFy>pyRGunaWGyU$U$50J(v;gJ?GS*DP-V3I%w+~82ZhW}NBNU6fi|$mvvsg*}#y;#N{~X(($MFzdP`%h<HDik!%`q@{3
y0u_y${r|m*B@?&=@}stH$_om^Q|b!@e<o90rZ?<FIOsABSmU{5b3heuRG<hZ^&b<62|>ahz<-KaRVN`NwgnG5<KOHRd13$;SNSx
J&p)>X)m*#`Vk9YUBFlYPxa#a<$*Mez_WKT)$kcHm+Z;rW@BUSNo)XjoP^U4oRpINLLklOA9V+la4>XQ#$*BN;>XP_t2U1oI)-47
()MjZ$|+_`7HgCXL4WHxlK&T2R)9xhh-JBxK}aSO(&nH{d@vBmvS<coRi`7gzRq6gJpvrZ|~6{L&@LmB~Ruw=pizkEgN4O_7u{*9
YSZiomqM$CAu}1X-cYdySp4Kw-}4(kk;C6>dB_AFJ4?hXw}q7LD8)#IVV$f5@gtGOgg7$^aIdy>?6pSyLESowjwfMzunYvS*|aF2
N6BTK7uVGLu?_`+cuRwr;KD<ch`W!k((?^kwd_E-WOAS(;$9k^R_+ND|;*Ume+Amm1U6*PBE<)SC*pU_neH+*S7V43v|1b)AQ&(=
&{2f)3Qe2^tF!2IHZA|tLBzPf(oL?4udTsLu?@wZI!1&=o?$!)9u2WEuyzzXTe(Pkx@*YLf29h;)2i-b}fL4Vs2G<vIw+x-fY-{3
$&cf7j;PedlHV7b9(lbfS!d2WV*6tZOSJylk}kHG<B=ur;zAbh`<(+A-3RO3~OaE+j0(>&bF<n|3KjqoiDYyc7$%4(A}QMMAGZ@V
}H+M&niuvt?0%w`!$>lrzfVSLC-g4bM1M4gG?m7oHzFO4yv&pBE#8gh>PGu;%bZ!iK{U_B(6X4X~3D_LvU`455c)HJ_P4K@oC6A;
Sb4sWB!o5H|7t?`=9)2;344;;bCL`5FR$>58>gT{As8QQeUJl8rK)8i^lau>f+D(YN%6EU!+bO*B7bN#`Q(&w4uHvvMoI6NVQNZq
a@Oxti#f6#$nR@Y3rnWBa@|B*G@^hwfrR=J>|Ug;@pFwUOG|O#o64g_LW?OJchG3#Cx&q-ol2D`d?@3pG6+6loc&(;;!Ib+-2X<X
=dI(r=%w<TAGy4Kz@mFeLgQQJ&z}A3#{WmmAWRHvpR6hD=f=Zt=3LAc0<n$&J{dkPx@PqEv_rh7||6Qn_#1H)P8X|K3UpLy|buR?
O7ZZwMf#!If_{(EGy2Xc2-H#TSScdH19P}*0!+eYAoAg{bfksh)v~`JjJwZVTjAwIMVtcf_1hZnl|`J;({0;uAK8+Tx|=#$6?vRv
X+<nMl80%GEUDT$=CcSX1&J7K9`zn{@j<d+Z8KovC&CpnkpQRvwbMy{LEFY6iheH!=bcug`w`Jfs3op=XJK{@nL~;S^Ouvyna<24
o%!m^%r-Qye!<E_s`g8<19JcV1C$a`;KJ(WW|?SG7s@m@`Yt2UM%ZSL;Rdn|L%I{e3p*I2;HBI(BZ_YHzVd%Ge%Xzm1+7Zn*N$jk
{DkHen??RLF&NWw1=TH<8IibJTFKTDU5}NI_q5`SHBh7T;3w82=}J9>5=A~-jUgDI#86;@;bjjIJM5t*xzD^r1!@Nbxi4@vgdX0x
<2XkrvC2&X3pg<MSfpe{xF&k@s2=~wItp|b4pI)g*=|7)@w)}pZk8jOYp2_ROT0q()0&~{WUKYF}}q*;%9FC3w~B?JM(9o&^7kfF
4cOBd0CTk<VgvTA9lc}@N{MdMf2l${}`QeTucq7;1By_aa%r*Ifn-D%6QL3CmlZWYw9%x7=ndM>%RmgO5!YW^n|z$7^l^dxROMNY
)M>@$9;8fh~&|e_H}RIC#5{e5Pm)s&2=Do-%aPxPbhc8Vx#kderkoWmL_<Xqo0fp`{81A3h$$4P>hcF8BpJ3b6B73+2%Hnjcu|1h
|t#hA^oI&B}Jct=GH%Y&Cd6;g19C#azx^a#MkvCF38tr#u1TxMe>R$k}u#Vr5r~Qes)uHenQ>ttINZr?tU7$xK?Q0^_!U@eA~e45
uMX>dKObx7}hS{j@t4K)H%f2eMon%$Fl=31=T-w@vomGE)PWF+F{`0f_&+48Y21H%WyaV51&xEG~uCX9fup#-Dzr>kkp+to#P4gl
M(2!fb^4oRUEIb^PM#ZjQxy1R1T5cZXKcK^7xT&M*ePy4i;_@HRK)QVtIl{T#=aL3FJ$F(h$klUWVfp;b8?ucsQ_%;~~`71tUKms
joxn9B-kYQ1UI-q@Pf7u1=v(4x3%_lJv=OmRwyw>D9je?~C^A;J)O8)DgrrwJxoW#FZrC>JIX?h;l?EUy(enPJxG=nOvIi(6o-LY
pAc`N<SW{uS4lvA0U0Bz?t-o9*4NTVKQ5EE9CCzFCoLfjFIlo3y{{HSSEeobXsbnPm&HQ`yf3%^{#ZY_(13?H<PgN4e<wGM^o|@5
3R1}3|aK-&e~4*tQTaxd(S2&iZ?wP%aUubEL20uzs*$+HeGV?uZY2v-2d_<!)*&c@9FXD=9`-|$sNnv|Fy0Dtd^2bdv`BZM3=5KQ
WqKb682Qx)@>{2mDrkZ>HoG>>HGuk2ZiqHmC-!@0;b%mj7}_@=sqK=#63yyPSZ;nU+1qH!=LNgJ;}Fu!n`8m6K@^RK=CyCg>v01Z
PosRm2OyOeA#r#l*i!1hr!@OS|<45-S+(}N)G-~a`5+=5d6KjB>rH~QHZUgKg8B+ImG5zcj9d^2ED;Xpm$mf=(W#D60{S74<E$f!
-H_}VQS7nVXg@L-AaMK{j9-Xm8i)0js{|zZw0X}ybiHd*EY#Lr3V~F2>^%iZGc0cpchGQwPDM`^Oa5JR6PCo=0f+%k@X+eH+Q+@)
%Kao^l=t_cTDyAnErNYEBj^7W>z2KcQRez{i&T#-HtXnEjrD&&M-xGM*eT6*Y&izCrI)B)j{1Zd<vt8)ASRB(aSX%;wW>GNkQ`sj
@KhBv>*Al;#p>q)EXvQ>sqy(E;Ts$p4F_OW?^F^zK}0EqzTb=DxS;h=btu0J*I7Cz|O*wNY7z{Z`~<5-OOoXlFxRRg}G141$EEtP
Em2*TT*V>SqwjrthX9ndT{yG_I)JMu4gspb^E+bV^dRK)I6yPQl8h|Gdp8>%h`*b;4?0|8YNVBRXLU((+;=jZxmv@$N9X)v~H!il
<K94*R|J}(<=<gD!yP!O`@|GV~(%mX-tqlovGF*7*-jSs@C>bw20E+SGqTN2TC@0Yo6*vs;Bnn1s<q}VK3E&e#?v3+N;xw3zXM=C
6c#>GHg%pq~`JBRJ^(rmAqzQ`<bS<O@dVs!W$Ml#iqLW+Q;fP`WxYv!re?aW`5-iRV-gulZ#TQ3x>Cy+l#tu1vr~G$Iy-6lUJp@%
)ee`>AuZyk6O&|nCZBXk?{7=Ly?=JtL+BH%diaDP}zpvcqQ|kcbVx{d(iq96NH;GR?G?92?tQ?nFQu=ZKCx-dcJ-IPDX?H2dF#LB
2}@WS<MBPO3iNOAq75c*MScm81P|F&25txV(@pa3jFON0)J~2Zw)pGV%wpI*gA+Iwkd}B`n3r3PGvx^0}XmzsUZBF0v}!?@L?ncJ
}jlY4C^uYI}3roLn!cfK7EhcL_us$6vTE3Lu_x<-L*OdI6Tw=4nuT+LxBH_n$D(><M3+8@ec#!cxtfT>WnS$;g$mUFoF+!h{)LPv
c(O!6Iue?Sr`P|8KLz+_i4ympdRw(XAgNBEI^b9L5}BP$Z;4Sa{Plb#{&@Xp*aP7kkP;gJ5);D5dwFr4Zt0}7Pw=M6RIDHfoB&gf
oC)GfoGqKmp$8K1~s%b6KZJQ2dE)9Qtn&}^|qb|^>*Mp)Z49;7fE?0P@Bd-pf=kNgWB{<P>*?U0d;XM8|nhfpe{xU*HF6=)R0~cH
T2RRYN$%^k^fr-^%h4#y{$7qz0s05O`;ZRvzZEN)A=jZX1R|kDpf)q-z|qac6|kPEKWG)Cp|bmT<Wl{we-
lqXz8&9FQnA13~BYQHKEEE;;?V_@w#@ZnD3by<+Kpx!IgU-LNNMf?N5cSSTp_MEG&C}DQn&Pz6S5NPuSD+toP4S3Tf%?y#;;6>-Y
M(EDO}1C^NN55`Aq>$>*`B&O;ty?KVh~za$9DF80X05IZVssI^hLk6E2j=H#g2RkJTyeKY@Iw5!=tNAI!ca$Bx!EA8M&^r@GEK1$
wp2(cF!2KHujg=Pl+JX-_)_!f`h6Mv2Ofxkn`eXEGRtdpScY|~3+#GcO~uov_5>09ED%~0^?EpNOv@fXX$-wN$-uQK=azn)3k&);
7jFl%<3w(ng(P;yaOMXRMQ<@2deUsai(FX$<G#ZB}xaF!<Dv0@;<vrV+N|Hp*SWpm!u+)y31OmlTGTzlmDZQ_*SwMKQzznrD|{?N
U-Q)=k`mtk#fkFtnwK1>$xnsQB`(mcX^t>a*6mTlq)<<FOq*YQVQCJr$QwXpGisHZz6DbLrc^cuw`^uw+~@78UzE>#hq^VyWibEq
t?k`0S4YFlvz`I^t6K7Lgc9gG}Xn<J1)?uawWQqv{1`pyV#6uv;&bzPY<!!*$#=c9NBZGvy9hV!m6f%Iy-Im}!Ad;zVQF5G8)fxp
D{FnUdQp*%Ilyc0$XOviZIAa7njeN0`J{;r^@)s<E*s8~OXnr!Go$#g2SCINXGfAtXI6m-U{_ID>yaO>{O0NyU%BjpBsRMpL_x&3
kG6P`^62~IOdn9rt5Y;^b+zJ-VKhvBA_w`rhtvf(50<zsZ#V9$$}46}9<eh?9T5*yH$j~#f#-YP!WE5liO;!jU4_%j&?8Hm5*mEd
m(-3AkVC3?^&K(2_``_6#92~=xD{Fy|7KM$zudgAXyG5CAT;k_lnvrTira}hs4LhvrO0K6lNMwpO%c$Gjt2B0>2lCQE%$k#3^kVo
*GUI%ziMDq*;??DvcjnEPe$%hRM`8Z|bp(XhW@P&MdoQo_8pKi1UK4HHWV!}78KESuXKfDhhe6&gfK3WNEzZ1T`*$R9$u1cyReCn
3~eENr8VM6%ktp~ncFi{y3J_-VXkL^tRiwR!`b^*SMH)@WBI9pgrXV{LB7KS{M-hW~dx-p?l`q)Az)hLa^$dPl66?+Uc9(ohY`Yk
AB`UxZX$>sqSp?mi%plaBL5d}?S?DKx#Rntd5Tg;>6!^Ckz^t-Wa=KM$X--oC5L}>q=r?Z0MMnBu6$FgDKHJ8Xb#h$0AczE)F?C-
b0j!M)-@<XbK{>J;m{wDi5{gj;S=j<nXk^P*1&!+EL(AfV=eTe^@epm<pIs335{O9}w{bz30|2_F|gqj(;TsDsJmT#(j{o+9A06r
~PdewEpxTkUDRRPgw#T8gKr~Q%Pn&4)Nr_RSc%ypkeUFrB{V)zHx-=ZBtuR3a4Sj^J|XGp^Gk9$<}$@;jbYpg8ZN1s(&lKtND#TG
%G4uoFU5&b*rKb&B`B|@W6T>hQbsb%ImzUG>G1CLU!sXOXrT{f^Xf`7Mgm~fx+KI-ao);Y2^K+=lGGxT*ect&;KR{soLfh$7U%`U
gIAAZ*PoJp#p70*DEb?dTg7D>9hg%>qse`;AZUoX6-UaBYh?drc=s)G=r{3@irW49FF#EH5X)lO=7<s|J+`;RCJPoV^51F4#-L+G
XRcfK4qp(2<n+N<<~u)z7VP5nD4j1Zb!{?RVfn_WlQOax<LAnPB|X>^bglwD)U{-wAt>c@{!&1H!G#{1ipko}x~e+}8s*^j|wKj+
^O!A|=>{1+4dIsLE>{&V(WKlso22l^Z1H{>nBkHeRjP4MIJ?|}(^Tz=w=k9sxE-x_C<KMr45hx~E)!+yvgmmkpIm_MQ~gg+d=2EQ
cy;rO@fHQ^7(&kX}zCp6~o<H3Z#9KT>4_{;GR_5*)8eu93Z_N8?pv)u+t_di@Im28qqr#O~KuTR+`-5z;S`rUeG=-iQ#`ail*vv-
Qxvh4c^*|bhsdgA5uJAeJ4<mcW|^3#KVB)yU?tS0xbo$Bwkr{B(C?}9rUY^y>(92Io1So*$`@y$i&3i!qfJWD*1CzbToDD`c+Md8
PIp;}?_K%ZL`<v3qGE5yj}Wa$QVPm3qin!H!^2B+VnAGVWLb>_w9dRQzd%_z0>ubex+<G!AM{lGG?9(5V4*MEoLL+-OKDEY<}#6y
r_Z$;~6j+gazJN|p+%hS5`ft0*Ed)qet$ztnfrj@!)f^iP0^tHug_(&#{FHzcu>Jb`OWvRIzaUyI}8Id_zL}Vsd-_9j^mc1c*wwR
G;9UEdN9s)jCM(}CCut|4<VYj!>%}HEaZAo0JPvdM!>~XFn_S2{fBKWwQ6MQ0_^mPQo=L&)$mOY^f&MB1yXEKxA29Vzn05inr)g2
*rECZhjs@vVbdNW(F4jzsdBV=VW!2zKiUYDbV+O~pi`ej(I%W`5Yry1+Qej*_+gMN?h=qmUd=$P6~?tQ2mR1Do;@4(#CFV>E!Re3
xJ*kX3o0N=a-8b_goFyixW73BS<5PT-6TJr0Ww*yp3-tSgI>>UjdyH@aCyG_3yfpxk9tk-|8k{+H}8pZw}rMTs6gT_#g@nZB1r!x
imY(<>?e0?HH!U(mif8NGWci)b9c!TG_g!48Dz(aznX(h1kbRnQh@@`xVc|U0mc_+*S8FzCc<B7HU47x3b*q0h0_A(sLJjR<aSa;
@ub<mT{TE1J~R?@2r?TCjU)0`qQ1Vhkcr6YPs-XZoic_eniOu&a_T|GXeb^ycY3WDJ+rawdCx~C^`ZR7RBf5uKc1bmuP1fK>B&+-
U{B+G!acLBkfFcY}3pp<Zf)DG}x*&D(iQr*C@luE*}?(Y{?|Cx8<A#fv{N4P;S1pZj*2!BYHfn(kUgkudnJYMuK59cZqLk^aDO3f
=jN(U&9NmKiVhoWSQFuv+Use|U%n|G}{#a30!R}OlVc*N7Te=NQ5<(y9MzH0tHbaL5bui&zs{mX}#e6Cy`D8TA(EoKegW4CtJ6|;
pO3%*P#?`-VXcfzke<$~f{2`)C5hb$=RTK?Sj^|f0*S7$W0O#a!k+ofy$MdZsW1~PDx*tiV-AIQMm#%0YdLp*wR8#(}F4C-~x>$}
zsndWS|B)Uzlq?NeY^pUnprbM@qC|Zd#_QGR>dU^i(t|pg2X0q1{>z)0rFM)6L!cIFoy=x%^pQ|di84Y^WZz9CPSB<xI(6|Odj0;
L0Sv|K68UVgc_;t%lP~2w(_<Y4|OY4F!2dyBMKmjHC)?)W%i1BP~iO)1A>#Pj%*&#o)@-~!QXI*45bjs)IkTCRmp}(u|fXO`#3b)
ac=|OH@$EWTnwzu#!dJ!_lEi>w|exuO0ctA@veK}Yu6fu>wwa~lHsYy0}kL684x?!N|S?hIzG8}{=^(QMndAnJQ=r^^S=%wX{13%
D*?H8+m+gKQ#=)F>4Zlf}`Yo1{h);}Iy6L#R`xW@3hbWrJKhCtevUS2iSp%*qo0%|Qkx~8wqQ2qz%9rKk6t(DuQ&?7bXZR2X%*7f
%7LHXmm!f2Jgw7NwP>I1qfJSK+6DRhGHzU>-QkcrZtWVTUWd^5#Q+uyn$%t|JZNvK$4{afcntz_O(@Hk38j@m~3(1FZKLG^Eyap_
m^?E^izc(K~{H~8#ktuef*U2K3@)(LD-5IV<$7>DxxnRiSJ27K#<Yp{S?p#z^)`c-rw{mlTe#G`?l4m^)Mh_R=^G<URQUkYIRxjO
j?dc7qTFlTeY9{L4kkc+dm_8HTh%9}!tviUPBZVH;yfUQ!fp(^Qe4PgFQzeM9(eEl=zVn=aFrKeHwbI1|@=*-0--L5~Cnmj)w^*#
Vs>aONJ?yuMyleu0}aKv`shCP&g?b?=yDftw0^T-_=*}CuHK5^MPEF<HkGsyZOZz7M-h<3;JQ}R`Nk~>jy`!xu)KY`G+4YC=@ov;
kXBicnzCF^9|uukL`_sBg$^jDuH`d2I``kg0&{;uZtyA%Il4F177_y_U`4HAwme4O+!<)&gLPJL?fq5bXl!QYdLaYu8fzQ<1?)T8
N~A-(oHATq9NL)N<m5qX4e>xN_HFCV?V{vqAJK#6R$<BY<7=9O-;Jm@_-nY~qLGN#MTn{KvbY>dfzCXdLoS8q#{f9$6hy@oGW?`H
dtof@GHML!JeSOjBs-R0kP(SO$K<<~Tce?;_8$t3zuDvADX2GD<7cL5RqU=04jI`{|j5Z|s#B)-B#65pF-65k#K@eLB5awPb`81R
90zz5{{kG@ogT(dbLeRR55npB10tE0ZN=i^fwur59O+nb{+EH|<DZ$q|ic28z6QL_(LNG9_8iZ{O18~n{WR^(@Q(oWX(tDcf<M}N
+4Ci-!4Dbl4kY4+wQLMiOw#(D=i=&(s+^<deMZ4u@d4c!OLzBt@?m;-}7zm+L_()Q|!F9)hR7uC82C#<a?a^!FbFBB3z;1B4%CMI
$=Mr7ZGI-)13is)UGL;M6i;5YaKad2^!8i=1S1;lSYP2#XpkhtLYP1VM?pzpzz*%!etNp5fg#FwG|aS@@h)d+P<daY_9T%ov{nTJ
b^_v&ud?9`t(N2uaA=zC?EpACM|h{RVSn)niMN;I3293*ZbTr0Vni4go%>hs!NjFi0>nXUpoGx)b^z%P)4_+TI41bP5((CdbX+#H
JR<Me<(pcmo;KLIE38}NoWAa4-YTpsZg^nl;s55&R6MQ7C|OC7e}2<`G<)WxjthY|xit$Sqc-~7guO3Qfo4P%%;{^-il6=egCVOj
S66-r9(dpb%Ezw5{B{C~&)mH)54|Jv(`=9iiZ{L9vO^0T~3?mV0GZS4d24P%&hU|uWEQezATv`oLbd~iude)lZ+4P%)9@A$v+|JC
<jdx(xa7AS?E`qwNI*1uOfXPf7UjRf_tTdGuAaekAkpb^UgmIb^{8198-ITfOcUGyz|5=vs$P%io)hvfoFKHRHGmD+i^;B}Fb3DK
`JV1zM+W}wq_GEd29EORPU+8nWqK8`s}@5Qsw7OE2-M=fM#AquZE^x^HQKN%)55$rAsjiX-Hze;(M>4f251eJu01Rkne`Z=uT<@6
S6H-5>k?#2t5D8met&s#%fn~U>B6&{u$dShxYjxtcJ2g_*+8&k==b=n|@_3wj5VA+N5uZz}c<CuJ21gmupYuUq6V|n2_dvw{K(N7
AA{DLC!PTpMoIn)y0_UxT~(&!+{quiJ&c$~7CDntC4J&UzP@9|UI>i@C!oncLEQM-F4m4wg<y-F7p3s^|7p(yr_z4u<RCt_Dr6!h
2|78FseGzAq9MUXBX>Aj_qIx~01`Erk(@5lXfeI5y!S+n-L-}SDw_a3HDFM(}X0%i=TK!bH+6F~|#7Uben<n!1rd@?-<{CEF<kN>
ZK=pUbfy!Z|PCK+RbWllH)75Mmp%eK`yZ)$RXybcz5zxMhEfWq}t{SM-(aYFefJ+K>R&R{;1cn01a?5Ui%s?!@TM(y$WZVl)U{df
O=kN>ZKc<=KbzlZHNdDShD&{&`LrL#xPcQnHUyDWC^H~E&ZzGK+Lf6h0BolI+4aTed21qsjl@XhY-Sz@_<sU<iyp$Xfc7}a>~{yo
u%w>GHadp*STU9Oio*@Y9z_fqvT3u!EQx%kMJ$?Ba=1L%8X1<G@*chn0OjcC12FOmXS@L0?WvgtL&!c{`d4H1G;xE*Y#bt6UCY1A
Lv2YmsCuqXI`9smDo|Nn&_DqLI4!vuR)0dVdXBs_NufIX`kmQPy_!0Wr#cVFKHVA^tJVA&7=T(cPouGs*T4cTpJhR@Pl<zbDjc-b
;zim1DYiw!Y-^?5uVyTE_<|M&R+`iJCm=saSKcrj`;bp>h<me78<5u=7rNtCJvy9<3%&-yg$(+@WQ)?;yKGG>duGy9}oLc4}H>kD
3C7x683A$u?b%EAG>L|<XaSPixU9S^31nGj(UheoMJQ|q7|_!h!uJ?2yLV$|f8I%qt86yXQD{5-`E5{@uG_Th}xFT>yRWjzIo!{a
iWF~I=FeSHU}M^{J#_Jxi_cFLin%&XW!G`ky-2bqmzsiB9^T+{-yQs-b!SSDNt?qR`LJ!XoHKq|oy&<<=sG*}L7v9GfCEfi)WwHd
@fi%}Z7*+>OL{GkSqp^ZQw*FmA3@jG~{*I6%oSp*6F&OUqMwt^ju31;?hcy#NU>`CdJdBGWb+!uv<Mc<v3D2ty})Xr$1b;c!vv*k
-oa%AB^q>E9nKY$SjKUPie?x!&XRoDyg%3vXF22!Ayh4lm7SQW)SAcDU|98zY}W2DH3H+#OA5WM_ILCHhYSX0G|{_Kg6LFRSdt_7
yMN^OswhlIz@m)e@{!UTtRy4ALaoqyaO=2m-nXYZ=S8DG<pH#0vVZ@#7{&N%CKQ5Tc1$j$$<A{Uci)U{?Dg502X71GqMa)S;*6bn
;YDS8}jP#i}~QB&GL{#|c~xkIwIWQPP|-t~StjxuGWU*JpDt-zNf{U}oa)ZS^%8{{@BsKaJ?`lrf7-4oWUTr<WIOE13<$XBQVv!a
Z+=Vwy)`CV?w?b3twfs)bvws7zLSn$TFBB%9aTN~O+&!Zj1HkFmtM|XV&fe;6N!j6EppbMm4$V8BU6~eC8S6l?ZTO~mf(NS2iVWr
cPDa(gOw3;co&;ipST<F-riM$JQd{<A}y5){f?3O!|w)(DKvW%S3MBO8wZ~tRf#ESS!SvPmaWZjIv6tRLg($o6%OX&5JC(!HDFFm
b~8O(sc!LthtQf3!?gJ-~y={a1Jdr+)x4~nN9)H5d5Yd8{z9PW-oh9j|F3xct!`(_l?r)Lz^@0)>5g}8%<@+e;1`2{Nh_>CN6mpD
bba_18u2Hbv_m7(^weK4BX2MODvm!{^``cW7A5c}Gqk%G;o?iGin4)AZ}Vb;>r&83=}mZk;7iF0;_I<MBfqNT|g2k`_eaq_nHqaK
zL`#K?Wi%8c8qZj))z{Eat3#uI?rrPt~4ZrRcY&X1hz=z?j!FJcZ3P<V>pERL491=E%Pnw`V91~b<i%%3~dS!?*;}b2m6^#4Fjjm
Z&FgbHwL3GVG?q-u}hHvwwif8$kDtw!(88+NUz>_k!v*Y*NPEX1sU}7I*RHRvi)weFfiZn4s^9F2l$})FUM7BFBvdp(R0os@qg?<
SaBYA5UN_YqF^yimPTZGSax8Xzi(+EiT%W|IXc%$!^0xl942wwDW53`J4aMt%UCYakgFYoTCfUDOR=K4n#{=4m8yMK@MXq=~;+)4
Zfz+Ptnn75tpy>Qyl#2;V&>0{=Vr0N^5H?o%7mq&YD)r2g<1WslDZu{5n-(!i3f_8i++L%?bp(!ni+<O7nPVJW5+9`9~$4?w9-u$
Hetr!!`5Bj#{UGcx${<Zt}*e82@PeVci{igBNH>O=7+I<`2K0e_idBj>z0NyUy`18uIWv<O!$};`0|8D!&?%!iqd<wX_?h(ODaKT
m0nTJG=rf@L9({}`xP43HFEm}!0lZF9sYro%zf4BW>_wTX)zw!P5=I{S^d}-B|_jp6ciFl{d#5|C>mj7wkVqBCu^cL*seWFD8RIJ
x?2@AgrfJ0|d$k(W+Z;7&TfAdGv7`*F+eh0?+K%3g}84R3j9?|I0g=cxg8phVV)%dE=4l07rzS@6fYm0`nKzic#xr^7XtuNbP`~F
FL6v%m1rwFO$K2Py<*gE~)roAi7^FrNbd6`T;J4Cm23$wNNk<)WcJUVMge{ll`RPHO8;5SBpsxm45_TzMvuYc?P*2j_WAmO*1?5c
|ny6NlF*)-Py*H$mf)!}%SWKZ0+bVX5uMO#hDVEeI)tFD_Bs8uExo!q1oO--=0u7AJ>$ZGUB%C=wgKV|1Hb1hkzaDKOOSo)yUag@
AAR}O8;9GLD<`Kvv8`r2%l>Wj)tCNri^%baIchE}We{k(G$ZBtt|wcPX>R6E1`wZgJi;4ocAby2$2rb^WE9sv4}KYagH@FSe)i(i
RJtMD5D3o=V`N`sEzyqrQusdmiGNde$8JVLxM&@>Hz8Lh0M<dJ9bp#Q4yYO@@4r4s;!&CqWYtC05lrCNNsqqX?*{j~VX9klqKwP^
7L)@t#^HEZ!{%Cz`+kd{A8pyltHpO!zlSj*qUCM|#KTD1Hnv}yTkOx5yt*-RVX_3Qp`e1~Y`TU4!$?~xL1d?V!A_`b;2#y2Tl8(-
$_lPh=wUhU<De?H8cGw~wNwRJe(0^;)*1fJ(_hyDHKu#30rpVP%Wc8w4cHo2`4l>Iq@yDmWR?!y)0Oy{iHKlcte$ZO8W-6@Y``Vl
vg0)um<Dc71lW0-={`{%9z#m0tGy>R$38~$@?A)9fvdpR-@lPQ+}S>lXCThlzUfAkL5q4)fGAUVEhe0(9DZEKwXT;JCOid=jnDVL
9#2(J1>=pRG_2JZ?rX??JKaHxcJY;Lmk$Rz0Mux)XdWnd&E^nFQ%A>mtDdZQ2;h`jIms;aHs*KHtfGVX-}fk<P*nO?gQo1(a=dt1
E;+eANJxuB~8zFSuLyQen=srh~NUW)E;wctY8{S2;~n7R1Pi+?8VU$Da9*K30;?xrO@bC+NO(TeT+WHFVE<<cL~OFl5%_vRcL@iR
4%9*mVI?~cAheV?|;>0`+w?5R}Mysa8(C~SRUFj4ap=3>^^7M)+!6;hV+xDglrsje_H5>2UitM1oxNuQyxZ5SVfkCYl^N5rEqKd)
9Cux**$zwDOh42knhuctS3LX>8lbsClDy6)HW9bZ(^UpGB7khFMmjdN8l2b0&?R;eF>=b0|-_Ahd4X?hdI9?3JP?#k?5Q1i}wOZ8
izpafwy49oV}iq8gF=qxCdK{c`NEov~6g-W;U!m>%q&C4#n-GgR)c>Yt?;G|3|d$Q}#-%vAh=8uWpV#`tt{qy))^v9c^0WUi&yMM
0uvt*9^Wb34Oo4^?^KVnOKH+_k5za+wj0cg!=;=6TGlJSs&i}WXqd)z-S-tIkVsgNX~uV}yi{L#Tf+6?~ykfy9*{XF7()Q1l$X(i
eJVwcs0fA{}7g<kk~|2bwwt$+7_&hT>S-~D$q9AWTx|LYY^CV%(8LC4eT@BZ(Yd=4V}PsV@h%nk4Vj(^MpNceaBqsA$J{T=_X`77
0b$N!Q8#p>_)NA!9){2l);y|+$(#~+^|QONj{`Y)SgpYXT-MaSXfzx5vz(2()B{<CIikiYdml4fW7xBffCuWbL;|Dk?Q4FA^u#${
tAr2bhy`#td+JmkJ#-C_^kt(7x*+Y-ZhA@bS0b8-v*nb2_lq%kG@BU}3UuQvhUpN0=lKkEaKJ{f?}7uPN*{=EGlI18x*VAWOtBC2
VZ2J7Mb?a#H%9s|G+ys*4}Gpx|n0st$Np~}D~yfh773d%7HJ(##!+zRf*KR4p*^To1lwjX2wEQ09B5WIl=#Ea1Ip1pbs{P*7m@e&
@smXsI*koVrKN`@~1_t}ptI$4e5@Fg&OeGCZ$PMz^kjJaXF{a5wQsF!HZy09tpW7ch#VS<3AXO5fhR>r2=AYn_TmGwt-_vKDsTD;
!sL*`dXRYS%N#d-!0tM2eMTB%!9UMpYUEpwKrzG2glE@TI|0fnjRINwz79o5)*)Jrp#!qrq`PnD2frOM9oE>+AF!_~4V){<f2tp3
v0A0a(8E-I%<%$J?Q9>1XEkug6XT{U=HzpCY`QSIY*!<v0Qt=I+$J*I}AGoxYxW}yGakKe){-*xzWGHKH1(>JHZH`QRR)`neQ0zD
%>Cn2hs@Ap`)I+kE6_C|fi=WE)D)+o(E#sJI`qhrsNm6QV<u{edT#9Zv3qovqREFO%|^kY63*Kl4Sv+a!)i#aUSQj^uSmNr{8p0c
POi+<Ny->wc*Y@bVvr=u-zK67cfpK><iVa#^j5zXl)78Z@4tUkmKfrLnN;P=cb8e7B(DJy@vFW1(v=}N5QdC&{lyGJ&4itVpsHD|
>9<f#lv&p1@5Det`~EsTHN-KDUt?826)HiDHp1r&2-a!WI?Wh|#{g6<+Fu#Wl~HWo{fZehAZJW~w5YT5t?!%t*cmTTJg_r!{mSXr
hD)qcZmD3G=9m>>5e-=XVzY70Kb2O~6TEUuN?rvNCiJ9uV&7CwXe?JU}f7nszO_;&Qb&3AZlI;e8+JX=YgZeG%w{`xwXc(C;@^j-
}B52A4mb}rAEjqA8qlY}0^^|b}p5ej8W?TGhi(Zkh#_(CEVAEaPPCi4rv|Bc92XB4hKX%PT}<kw`xqZP(BT(j700KlfB0KD%#^YL
uP;yEOL%}tG;8po0RCHj*5opC9DdfJ=hZx=@LXUws`4%w0Xar8<4cCZWMrx}p^MbSw9TIk6w78uFj3Yg?C1*AwL<RpI^+erR=8`r
d-(kJ<2(n$VHFU*hg89?w?zsh_AslOkiR&2urr2ZfwslV+D?mCRxPwH=y1*t#(1kZ?3<4OIM^^*Dv$@-dhkW1>X36T0bDHe;zN=f
~>0aAZe^5<fEF{!_YVp4xibz3z>EK+|{Zj$<ggrhCj%q8>(2|w&3^EceRdgqcEWd6>*M&@tGLDSugS!Dh?S(EwO{~xOlBSw(<drd
*+?;S}|xgC?t-{FAF-?eC%%2rI~?=FbUUq|p%iHXSk)svI?8}%)mRm>*ymtH~UZ^paik#h$T`OCh0Hp(w!2cK7W;~<Z^p2J(b*p1
h?V<_)^%4HtE%AG%}=_=oD=5v0@;-UZdDWw49uw5ostZ0e>Kz-%UdqW%vQBIo~YF;vy_^mgI*ea4wmI83;8TFU5=WBfHKqaxY30|
(iMQCJ4d&<mdz~yH}Y_<C{I}6pdM#if}5&$0BlD794|Jzn1f5-mcerG!p*!p6Cgz@++Z%F`gVg)$}^x^qd=P^OtbfY4Q-lCCj>FW
od3mWv}!`L0qk4)`h+e!Tbua&O~7gQY7%YX2}?i0mDT0!Z8&Cw#wV8(PTP*Kyn1Z(IAfG+HfC(C5y4*df9L+Y%$A+@tFXA`z9P+!
~7*M#4UguZ?uA%OuA^~C_doU+!j0B8;$h<=`(ImKWLE|L?-(M0*A?iGt6;f}-<_h|N7?-g5j-f39UiRI||%?-;>Lbr6&J`HO`d~U
Jcfmlim7EIgGOGkI0$=&JjUdYl3A8M$?ZCH~*Gj;`2i@u;=Wm{|~V}xzAs;{l}1Hx~{v%Y>QM+gjeqxxdNXU8sftpIcnnN%#OZ+c
+oF=;#`G^YZqB`Wo;3$|{~>E^SaZtd(Ga5`q<n62DU$~NBvvI6GyhNzeCs}S2U^(N>Rln#|M3lQR+_S2d_VKW(FEC9SU8}R{jHt;
~wkq15ZDQtDSQ3piWy2$(5CZrI4FMaRpw?$20psnhQflx`<pDWvRlzYq|;ZVGd!1KiSTkMN304Q_dL*qjo@e(`sC9!q2apE`t8Wh
8S2yeiJ0A!XBTW`=d;YHNNaDn>VZ>|_0&i|-y*q@v5PSY2nlSC%CHVT=f?G^q1ZM)hy@WcQ1dyBne=6^A)EF<_e%+~T7p9Bf<zBL
m3?yS}J%{c#bOhU@#R)XJ?EG-X|+A;MVPy|HqI{?;l_EJIcn@1t|jm5P5%Bbx|CMaR+BJXQEaSY-2()Yf8@fbG}{Px8Fz;hQuztm
8ze(~wc3CfW`CZS(Upw-UZOFQpaKQIP_es>Sh>Wq?gi!~XWts(S#QAexEvnZio2Q{JJcbHbcBUxK)-vPolTGiLKVF}?k<5^$7$Wa
2r-Kf48h-yaEhp1$2eL$nF&O^c(aYTK1l%dVdfR8(#hrTwD67^xdvo?<dYCciQ+0GiGK6p~JIUfax`XEJ!`tT0c)`zuhJ9`%?VcP
=rwLLPG@SBm)*Dod@Fd(A780eV?KKjKkaN->wmB>3*y`KN^U>qM?KOZm58U^vpc>j1vXa$!PX1M6TGs!w1i3y^iiQ6{5`a%zVz3U
{^hkIn$kXF}aNnfj67@H1A=ew#}%T|LzYV4Fndh>qQc0_lJ4fCxE89TpSOgqG`Wm-}qv4!sgBO8&DLccQ7CjdU5iNeYVOn!Ir2qv
hUd-WD3_!RG{(8=KMYj7R3<nzZ#ilrr(Ac#M0kSIs#ftswC<};Z}SJaKyoHepG<1;hAy~;b_cu;>|-FMN$*aW<+L_-PTB+dgzF@e
)F(kB2Z#{k&bHGCHH^HBTCugCaSuw6$i{IZVIz((v|I2gOyWGx4m_%%Jbw&9kw6$7!yhR!)fqc1?GTISkh7{r~l;@n8)rk~$W^=U
gw_PvOqlaY3c#F_p3^6S*^q)&VZ!ska6mmB>TeN3hwgWW{!?vovtr?p6r(KAXyjkY@kmHnhGXB^FHvc7D-y#1HUT-Mmf!zLT{9IG
Gc=)$;ig5)!vv9tsdl6}7}ZeUYtNSx!9$KX;u(kB3(2mpKSyR1at@6h&PP8~vep!K8L`w&(BrfnkAUB6ygW}K)TP^9m;xtjrQVTI
J$Z^#%iicyohuSh=cVVC&!`efhD*~jR9ZY0i?s(o0cG3gV4XC1i2<<2H!l!YpqQX{{E?MIL398kzrUG2-k_1++Quz}ccU;`QVWXf
5ih88kL`QWi(#bA=p!K&p9fe+dDWhhlX)s)2PMWZRHOwuO+{Z#<WlpO`{sb{bnQ7Goq{jTLs)p2Ppvq?j0>15SG{nIvN++*r83})
;nW8_gbmzA=B<kPhyQCZNR?E6WETxDcJ;tT;bq9cIxiN^{rjiXhP@9O7_sjh%Gp>Z0|?o%wU^KlsOsy>fz8`s9)<>c)@&sIl$M3&
q`eVq0h5{9<QSA<$!8q^w^Y;f!h_x=(yOkg%*O<t(2^9{QD^X3uR;<>)-=KdO=dj>m2Gl14v9^xd`HX6NAisUiqN%lHyRO5SihrW
^83cbb}&~xTv?N5Q(UOl*X49mIb^0nUZC1x3&dkp&1d?RZ6+lN8IpL5n;zDHwT#RQAaL>mMg!!%E)T%a9V%{kj`cFJKWjkt!yjuj
q%)6|o-0^T*cK45>_H`(6qDU{Ew2F?+ks^$d4Z7z59_vmlHlFL%kJF9~y40g(*4V2%H+YzgC+j|)#6xWv(-%p8KObbi*-oU9By(q
7%S$gFA(L4Q(=5KdDV~2PIx$e2w-+P;<6x{HsonFDPOzh;$p*~f_T0R=F2031q(`F5CV1LJc+eY<H0q6B@>8HU#ZEbqLYu#AsV=t
^c&de|Qob6L-|GG5xbLCsNW!KNn)*nc@G}Vc!x4}V@o;5qKzwuS|*e<U`>H3`4qYao>pB^`;un$pW=$%?LRB`dGBaOkFq}<(OI!d
JaoHs^Q#rX{0bs0Nk0z+x4P7E4K;fwgT!Ch<$Fm13%!i1NnPIy!^v_O@+t*OPf>3-8{2JG>!A7)W~O0}zI^n$gFmvJpdF3yh{ty_
;zZ&W(ROS%SQ(<RqcKGVW_PJHs!`9PZm${K(6Z&hBb%*H0uhr=!^Q~l4BLg+o{ryd7cDmvI7dv%N=41G8lc=IWJU`3U;!n&%q#l4
Gl_IkhfmFtQel8wJiw0S$Wd3=G~EbUO?KB`Y^jPtzl$5cae+v~@`gIg-lr^DVLud7?pT=iSbP5x1DB`phG3Oxpous~!X`~=c7+D*
U7EJf<&dr)(9so6XBejR@mrCFm+ZOb$6yzW!nD*pU=Y|YqL*S?N6rpA=0;=H}vmp9G%R8xGv-l}`m#O|eyZIf$1YktaTiiH+GJ>T
?RgjT^a<SLrNOo2~g*UUc9E<*`O8<>P1gv5p+%zWBYBwypMO2l?@yh^>h6>7$Bx?*bH`MRC?4~mY;BuGTT?th+KG2&)Mck6ihc|9
ANeE<HGXVmGUD$kJtEP1hiY6oK%+}JV3LdP?sB!IaO%fq$+KI1vKAknktU>?wLNJj&qN=2dGA=*teS)GpVmT{|xHd7m@UB@I}6<_
Pzqu0jjj46KQm$-f?FIzHz*Cb@}_n3$AHU|XoSMuHXKc<)Qv!5;Z|5+hbF5bN#gFZb_XpUf|v+u?_1!+EBf`sQ)r?|A;4_F~LXT`
3hs3!~;O^w;qB=kxuI+$hB^QK3N`a{kf$8XDxCe+56T4=^$FA$u5iY*#ME0N8#{z&OYf1^J%`Or}GH)CyUvEetUtmhoH3>t4CtTh
_<Jo=D`;RZJyWV9G?Y)d|!JT&3N%5QChF#*rX$3VL2a{K!YKbGa4`pgQWjWF1#hY6|?m+3AWR-M?o@0W3AeTz*>#`Cg`1+o1K9&*
_qduBA8(=kx|dZYior7KfYuMq(sjWJXy*7PQKBkBa(8ci%(EGb6PWM>c?WP);p)zOSKAWQ6w>YE<POP{zgb#5;t<T{_EFEP1uvbX
#F<_6KG7p<qJo-a;wv|_DME9RQ4Spx}QneA?RJ1$5D89WuKTU}>ykB)Ji+E(ECS-dQf_I<>gYrSWZhcch59=EmuzF1nc?5(HBt6>
&o4#KcG)NI8O$gt8AjMGV@vB4-z1ftaXikJ>B)WR$p8o<h`=9-}0HmM2pZ=#XZle3H4A9qjFmxo>G3NZ{cc6d}!(4fkd1d6AWrZQ
AV<Mhsj@2?&%feN!B@Alhm29aUiu8+4$6D&{5%}|B@+>+<l*(Ln1d%HTR_b7+uPYi3DU0%agan(l92>Ka@4jOM<s1X#E$@i(3Vw+
JTkVQEIFM^&o#;6{%n37Cjueyu9Q~I`Z>o#}vs#@Xua6Hqh)2v-m_vB_>mFZWV-!q&?H>NS)v$Gu_p=W*BdyCF_l=*56cCvSJm*1
7BQiCrtvAa&8oQn)|AJ;he=DF<D;$yY@86FxLVxmLob<8j?uW0K~PNdvMt3Vv{1od{~b<JpcGIAJU(ot*$HG-1f^Ap==Fbqu7{G@
dwDH>GM-X;*u)g92%ZZaD7S0vf(QvJHaEYzvf8!)sgQZm|nhYKb+`i5U7&b;iS?~-R&LAgMy82sdpC@(1=F;lvtrtOM-ZU^W$UM(
xn?TDiPpwyvb;ckvUdqwp$St&zJ*^Tbj7(kPm)*3~xkP=|@8Qljmk^a~P23O^xjD<HCKUAlIWiSIoW808p8aevO`ew(~jwkFX*oX
!Djkh$(^DSu09y%<a@u`6`_~*S{ZbK~74iuc^2)|&08(pu|a}MdZRuxbCIj4IBY;75-+3mMTUis!*1&4i*ehqj~0^wrlfoi3+3|e
55fEj`TXftL?KO<j`Cet>Ue#C}=qi7LUPPwd@r(Q+fWprE>LW`wN!ty~IbV{>U*=TmOG!}uSdD#06ZLD0og4nO<{RLk2A<_@5(BI
PxkImtRpUDWfkFLLP-*G@oop@m4jBy{TKTVW2o8>z$>Ofb{D$?T&j0Z}Y<}IjKEdh(<-jcUEujCs0O3ef4fJT76hIb-f^d#h%#Z^
cT4W=zeO(B0xEp$#vGcGlv0gSc-n{Kfd$#&5ED1k1xm#HR84Jiwz@;YzM!1eN5C(P%m-|JR8-i!EYJoab?-)+Dy-tn79`RMS;d{5
tx{MqRT@M-pp`n$Hoxdm01#daU{#5<5sK7<zcUC(5~9%jE?H-7F<WVht98e}X=Z1D<TeD$7`taOJkSfu8IfohD+wR|8!&4}09HzC
*YDd0VdHyWoNW>tccHu+Sojm(VnGuuP!2NRHObtG!r0>HP%E_1&n05<K^v6!Igq~d1|q}kmFyss9hHh9)g@w~pxL(_T+dB*|g_#?
i%a5_`V66i~0kI~6g_uo&<-t{`LPuKu(1a$(_HN+J7uE>dIZ97p(+LYL9Z7vo6kDonSKg>a7TX`F_Z2@3z0P2S60njP26bI~pgf1
3cBX4wFXQ5*v^&FcFefW{vg{if}i{)y^rZ<7-s)NP0)j=I6)aQEVU}eTzO!qVv=!CHWScDBis!;%D!=GDp8U4BMjY%8V4y{eNfb>
&sq4iVVM79N|Xxjo{01}ZOgHL~-n+=Uz(3={$ikVTF%gRNgb0@ppe+A{oCp0sIA%%RstffAApeS=y;p^H5iY%owghF)nFZSl<Jw4
5MoM89?eKw9K4eQr(4i&JLGDsU0Rcm7*C;gaPYyI4olWhfiYuf^#R&CEZi1%*+nsBv$mO~QCqIDZvlxu=S3(em@|C-`d=&FBNB%$
P}R%1NN!YtREA3f3Fu%;b$q)bK1G3(ATvitZndp^RYULxL^f*MK&<FmD3jI?<JYi-JUNI$oL)(<Qr+j_63Z41}oL|gbaj;Hfk>#b
qQ$k!lenP;QL3)*D2d(|n)n?IawI&J<$eG3d#PJ#Dn7Br1&H`RYj@u1Gdo&qaOiDk$jN{uNVFG>-`0AKM=f%hujP|OUcXh@qzpta
f8O!|3?X#Kn|C);{gqHT*<Rzkw}3gUALZD(plwxUVNTgZwPL&95m*@*wkQ|)IdKWH>8PMso+0}fq|DCAfVr=nTt8?+mIgMTO!7?F
5>*?=>U2#?n#`Y=@`^NW!ULfRN&TARHZ($847)(_KyYzq@;+X7(wMcti`d;qvvZa%~AfhujyfR%8DPBLevY`v;vu3qHl+T$!8*Bu
6dDo2&fXuSV~?0FntC|&acd;+)i-a+%(3S<zTpBAciRE`m+-d!ns!C-C{O4_UvX>AV4NI%syt)H9uWLqy;+P0Vj^ppLj)BE!t1dQ
aVrFVD>em~|7M@RDiVJZ0CCqnQ7C7t1w4Z!D&HBmWjaFkI&$X1m#Bs?+TP0R*=%ZrfkQ1YF95kp>ZD<mo})2oq1uQWF;^;ty?<F>
lBPD?SX+@WBj$B<M@>5$wq2TdbVN~>4-L0R<QEt4ya^kRAhJ!@!j4HC=kKW;~j6CIa0x1Cj3iq5%?eg+9Evbwy8_Ar6AJu;xUyte
2kiPuBIWBpfQo+ZzCd`(WjypeNH4>bINRioGC*-e<>dHbN`yGAMU8uQMsSX$u3L$x~fiE>BSLJ#VCZeV4f-{1p$oi1pC8!xtd>aS
0ZPd?avS-+a`)@h!c8UHrocGj>2OhEK+OSZOuhl_~z=A~)d10Z$0P8<Nkemjj(b~n7XGda$ML;=u2Bl~4h<)5>R^=2D*fUgS7F)`
?U&Exu|jKQ>CC8gV+V(L-TISSD+(1XS+<E8PY43|swjf{?jXX(Dx8yS!=3H7RI&Dh+Z;8P^i@|oX7^lu$g+rQd&qP-8Owmkrb>ky
~1Sxzo1ymN<^o?*JO8=&b(IAxIEp4xMrJE(4yI5a}-g&wkaul&qRgNM@IYD&}-D8~#p$&9$OOwWPElG~W+@I3E(`TgM5enk8Z!`k
?*=p^_wHq`RjDI)qelA-Nih@5Ee6|8L!fC9NY1(&_T-(;84in<!Qjh#Y^&`b15)XNk@!xLZ<tw%W?Ijhr)=|lNk0~M3~T`5N$)L)
UI^5HgCFrk+WRI8UjCJ{f(P#eDo3W86>K+ESvHPOE<RBiump+tM0khVPll<-gD0ijGw_#0KC7lOFJpHN54hrS8KLg@x=(sR%`#0J
`{+^DJU?J%9IPv~=ol~$iw6@*@Pm}vDP?<V3miLH$vA0ha3r)v2;h!OouhPC}W0~76418sW%7|H*E0l1B1Py&^AIA_u2niANbGD5
$!^>Ef2a7dTPhbBF3K5XqF^!bdb)u%}yp_i))tzKTV5%F6EwDIeq5q#=ET0XgKqJQ<MwtsseqP;H~ZF>Oxg1zzK;Fovwcb`*!H99
#@&3LnnF7SBIC-K&v%jUh<^M)6_HkoH1G=?9V`GJ3s8}9!LzA}K?4GFy)A>ruww`E>eD!Pet5KVeT^z~l4pM%o|TslGJ8_v0Kz*1
e~H(@Q+2Nl0;GaIRwE)Q_d`j(x{av47GZtrvkSLtkAq8iKzlD2DZYZ%tIbvLSNI18b{dO?u5MP>NhG;jzL4z!ipANSf)pMC1yqP^
;+il8hLOS8JxPXD@1r(O<^ONE4$Ra5m3PBvf~eTykCx%%kn;gGvkD^KUxccPg;nO&^Aknp7_LpD;PG^*7rLa&Wws9Wyzla5pRYSy
vOcRMuhT^c#CvSt(bN4nn(Q=T+=CYkIsg~DN<GFaB@VI~Fh?N0YTV)9jAO&0W{fA6<_Ik$H3p)}jrM!#<jMrl%Y+qv2nOdv7e`Ln
DmChCdKa|M0<2j)ub*#NQq%e>&TXZ7kEmpUqX-nHLHevbVlo_gW6yI8%{c%0&*<&O4G!Rce2zt!|4=*G5j>1WZjmi@B_`X)7>L#D
_hjmBe_7`}=xE;;(6;U1>0yn{7PL!;4@Z_K&SF#Qn_+}XjI!hFW@_+{j5ZZA^p3Yw$8s`Cf5rp9kxxn&3UXq?MXCsn;qS*OfM>fp
WY!!Xac`*eR`9L9CkWbXxZ(;W|k7NzU9UZIGQQ_8uJaRs~%nOR@GqH`*HY<(44AYa-R?e9I3E`6jnhd+U#v^A=$n!Dy!Oh<MKl!%
R_tO6xqCUi!>3w>dnN|Pav7;`}oE4AC-c#lE09=)Avw2A!<+sqzM89#Sl;D&~MzjfggO-5>OaghB`-s(~82Fv=7^f*bRCd@#r3Yq
?FlyUQyCViSQV;XjvUL&&@ebLvl_Xe_0XOEo0IM<sFhMJ3v7%Vw>3|~TS!+Dz1FoT_;UTWBa)`MQC1|0;ig@@5rsHYeOQFO5f&?{
6<6QV|RXAQ8-=!n+a-)1ON^qRmlD|_?foJ+ZvTUTLqwG$13`;{~q3>6^nY9=V1yKhT28cZ|jb{XV-O2by4r?g1VDu(M6Km`_~bh!
pC@MhEtxeOhroI-S2(Mp)R68r!Uz)Y-yl8hZ?B=#;f;DRP_8scNsus`ZYy`d=9pN;v0U`PbIATx{xuh%HK*Ojv=qm-^nHfOg!q>P
8o*eo!K(4WyU-C_u*#<d~*&GJ|&qDmg%pU3Ae`SP+^KX20{LAM9`i*Z$yA>Bo-7l&Ier}$cVz(MFujEV#>4ysv{sS2Ux2@sC?Kv$
6q^e`j=6U+0APh)LB27W^R$Oz;jT!{=cT&DO))m6k&KS}a6@rXU+5Z6xeOfOzM6En~=wp^BW$KQw(2imy0J$3XwMwcXz&}VT+`jO
h&SfROf!HH*G+dJ<ggRDNJmc=TXbavS-ycd?TTsmU%;`WJ@H|mL)zNB7vNbhW9q=s+z0b`)osebBxlqz7WNmkFb+JS0d8fc+j?wy
0k)LoP|vq;8$#xL3@S|L4G6_9>%@E(qtW}ZRY?;g%QlOyV!Q<z{!4|`G3Z$HU>h<AQ0mzTFCl2<e`jQ3FI6feZ!9B=9RdpuU>biU
(}7=FZuoA`|8agux$F^6#4#($2_BnFlz#cf%u=}drxJabGyaXocO=i*Z@zv|#cw_ArgOz7Dz{XMyYiwXQzon7YYJh$Ij*wbN7$HJ
xont@^u5aS%kT#amN#Va|bSVmI=a2be10K`j!dtDp$BBX5rg|MAlPTH>Gl71cD5`Hsok$!JbNDPpWz#!jFVgNvQ@RhWF_>yY!^XX
&o1r_n28Ntr*5dP8q2`nd0WC1mIk!NE!J9*MpOmIo9P;8>Dp!FDZ9Xva1W5-v^nWIi=Of0;cFSjMNZ`Vy7Ap_I$`(feul(-9oN-y
>Td@LG<&lpBlj_kbLvY$fQPB0;C*%)aH2}!?qRfONY-$=g~wviYr#RP^&g(L<5PWC2${?!0LV_Lj90LL<Hs|)so)#%f>qH8)^e}#
%$)Xp0h<#cgZF8AVop-ry})!gL1HwaS87~4~)1<>srbPquSonq_|CqTVPlMV0qWoDE}ys$&9(piF!m3dU5lDJB^RGrfETSD3%7Zb
Ka5z@A>mGrx&mGH|}kbZaDkr*z!6BsJ4kQe~?`hB?Lahwki$1|<~B*Zq)v74gcydScpwd%J6prFOY!|Zpz;%_MSG&hJfKc+I0tTC
r`-^j5ZY?nEDf`WA$`%X!tTmXx7RftYcnQmxHDZ5Avz)R{!NJ2ccg}M@-s2g_<MhiPv0n+x7gs^p$khU$|q~Dv(gx`i7(l1j?V)%
^_7{31|G2jS`6HOrpoag>~h63=a;N`qlJA|5!TrqYBA64&^>r35Kj|yJ}wz8ur<<wanM#@{@1}jFM#+ujBW;9u}3%vvlf`5T8w4I
0un#_39y8}S@k`_VlQIqf`*Cq{d?HQtcjNa}(50SS1D#G@ig0x+tA^on#2)}$8>6fA=F^r=T7)og*27HP8C}y#AApqBkzRLh`HD5
iEr?(KER!8LyHk*n?)tz~4W;ID%XIU>=POC&uqEA2)at&%nb!az4VTzE3cI*Uv5`>~kO*SGxhd^89VM=R!W*GpvK>P6}*<R$X9Dq
TJU?opv3P@W9g|N**N!xoW((eSA@GDo5ejg(whBtt~(Aq#^03fR?XV~O60O)Q{aef!=Y?*3db`{olSF6Ih+`OgrubyFoPm|Mp$E)
sx)2Jbu2g<~{aCp}##xNx$UsTr*dw?&-G{{pq4GsrkDi~{0eaHR9BKN^y;x#Fd6VC4z^ovT+RRu`f`AougH;uGihLL_<IfUQ+3ex
XJgv3yqOJIP6BnIM7&exe&77?GF>BLXFAv*$I*yw$O!0`4~!;iN*txpbLaA@ANB=;Z6M?<%j)zwTf6qX*%i`uk)@;sYpQ9Swx)<c
@n2Qp7IRq_>tQLo6|@ci9~1!LRsygP?Y##xTQt|I!)lOWP|DT}ZjiIKKGbkgtJF2e7UNYd}DIue6f7lGkGCW(Q4Hp!OfJ=Kf1_3k
m=$j9Nl6SgaP3ujjG&SyU4IY-Cy%<7KukL|z0Uub&AU;8NP<$H*qzc{B2!fwqx1POx+_RP65c>Dr8-)XE%y?4yM--!^s&Bg@3l_p
aL>zs7`CJRWVT1;d1u1M|ol-g?u859Jbq9p&?I%cch>BTeLVl?+?k0|smF6;*x-u)ul%aoaf%Mv*^dXM$`b`3K#(FC7=|0TKdAtk
tbZNRVANcX31_Um@m>8DEYrP;s%Mb>*oTW8xjHdsJHuji2Pboa=r;4b$Cm>}9~&zwy;1hUsMEi$4PAq4=GT6*JU#@@@u_2nl_pvQ
8m6_qT86O_rQZS#?yw0<Fe!AldW3mNwqC^WpEGYU%R)mFAgH|yKAv;LtrF@(zJOap}X!L2#i*vEC0#*NcJ-
zLrK+DeH67hX@R&f`vGFBfISB>)dSNEjhr3chFHv(Wr-o@u|thW68ewn-DbPjF4LA2735H;Q|@7f%@i34bd)-VmG(XK6VT%PMU}B
@Yn-S)I8S*`I6ModMV(k*5OSeAnI`6C}F?PzOO)%qI0TOTCssode&kvOh6@xQ;h<Ae2r$gZ9FUHQwDOEx!$7Ir6Ul^zHCHO)a(t4
1uJIMG~p;ab;(tC3Z~XWqy!i(7fq)Oyd`qGajXEZjaNzFRbZFGh{Qf+Nb<7)bAe+j~E*=Voc?Hb*~}TO+<6NyEd8=9lR9x7%=*WG
j}a#AJn<171NSRAj>t<A|rZn4j)8PbsX?i?9y!2W7~`qXF{If7-&a>=oM50a1d^!*?@s<he0a32bf_a86#0^3_-3^FQ^Z<9>w+{t
$>TprL5~6jP8(k(AM=j*UxKMtqHZr?5^#6()QDMir;GY8uP=_xs>IqM--JIp|kGgTAi87HmLDv(uruMkJCmoPo0mZQ$rwvvpfSWX
Cu%e>=-bG2xL8&7TKR$vr*!ehQwX)1?VQ`Q&nx38Mpviu-_=1f}%?(x|(Iw&C0GWF33UdLMzd+lvC;oXfA4p9aepB4nm^<Q~iz-*
qx;A#}1OV>9lv9s|ggZ)j8IiWk_T|^iFLCl!~pD+oZmRgwA$O)#|KR8IIi3*a0G%x(sbJk6~k=J)jj3oHYO~XRX*ytOav`2xL(jE
i$4Pb$ArMVn^`4NHvy}M#Z-71z<mBiE+>jbQCn4`WV^;zG_Tb7h+$aVlbUO5$7Y-@MIeWKHKx5_C~S?H`0B636Yzk(c0Yfojwus(
8B~o1`Hdi&44CwnBrxALPO|muBBFI0&p5`1#J)!&7Y7qnr+w+_%3t@A~<tKwVXY{P610y0uji*skO-dJcfscXSZT2-V1;D1mr18s
=qB;rwOlUH*_)^X0g;e=wjHjY1GL*XZ0>Ww{x^^BB}-^&{mB=E7Oob+X;z8ZVp|d&CSX@f7$e;I2Mrs9$nfDcxH8r5^6ERfY90C4
z14KLrXBGda{OyW|dSM&BwqWEe5Zo1ZQKqw4AMCU8jUsn067!9^`6~5xrPch!3N=sT_PVI579b2hVr?b@Mk;c*;4tyhla?p6kzeU
iI-4ynV+%^QI=rd9Nc>yn^02{DP+g`41Kf`5Dun;RQSCS18wZEGL#I+=E*HFxAUC8h_ZYKPHe$U$Gk&VS+ZjBKAer6QliaPi;Oc`
S`7c`O3m{KyIVZ$R}-PleBTVjbQXK+G_;|O)&Q3K42v2g+9{%Y1tsOip9lpR{4f0W%l4BzP-WhA^^s?FK8Ila#*FcU#cMNMT1EDy
}DZegDeUEFD*#_8AVz=kdVN$Lq_5OASMR+0tsvInc&{8s2l)ZTaLO;oXnsx2ZI9^x2r~fj$@UG*VZa*Ru$H6xsr4l+ODb7i>Xbkx
@u9A+lb9DdK;8Es(_MGKSeF3h3g2wRj}vVLQax5&-*q$yXt9eL-Q%Qh5&TXr_=zz^Nmz&>l&cZ+8@OT`^RF^e$#lZf4(E(-wKfaA
)yw}Cw~IZ4O<cq0Ihxj<Alu#rTF-5bO<jF1ARlxSgRhYIGtxY*44T+p6gi84At2$IXx_I=8&nqR%g0tT{CSBZI<-1u|cM4>+*Se%
iHx@utN$RC=>~zo`P~zchw>65gsvgqiz8DYgS_@5{LJs60X9hw_{AV%A1<af!2OMO4y%~lJ=|yt^X(;!auE^^uL&<#k0qlz;jBM!
~?+o5fQ#R8MkpczRc{!=ShaTn4rH`3WLgEP&zpQ7Uz+!`oVg6)(-ys9XAb8=&m|Rl}h&p^I<nY(TSwp^K{a;>bZ|aQ(l5GSR?49r
D)PrXOtJHt=J=6k3*?m@I!S4uB3B_A3hu#P|}cl?aP4H-dIK0htNrT7}ffJiV*%ct4RN26<R#IU;>YKJ&6Z^TRN#|aZgD*9*H*5H
~{4OzsJ3Ux|OF;0~tOO&`D8jRg?~{WbSdg!bt4W$5w!)z#UA4Sd_1rl%i4j(GIIZ8_$EAK#B=afAj^V7k#IBs?3C!X(~I23z(fLN
0DvBtKN}ToS%!-8|rgCyD+W&EDd2lpHA9~fYyJnhVW0Nk^T+oT0CPJ1Rf_ji3eX-!5ScJ{bGviv#DkU09QqJ&K_!4*ht3=jF(U9e
TeBPO9q{5TsDBw{Jl|y-G|m<bw~^H5UE4vFvo%t<{atB#?#PNR2S&uEk~kjF(DL*MM4n@Ha=@#h1FtVAPCn_6&j2GTmgH_!+Q3iT
KmlqVZRxW_H>~2zZfR`r(mT2GDM4KF(B~lu_W;Tu&>hpRgE2S;r7(r%j5pMfOL$pM}OGaUaDV&Fp5U&@=;sv<V!jaXd`>sfncxlA
UK26!ilQ6PzV?9Dz=_qlvJ|<GD8=k&nd&<W2zM(g5pg-g3XiBnsI;7V{{v|0!MxlwZnfpsiX>K+g(&^f0#zt=P611L`>^HkVg1N4
N3pSh!)Q$34!O`RuT_BF*%J1A}LuD@s(14q8Fd4qU%(P?br(>inI%y&5s9~Oms__xrBba<Rpt5^sQZB%rQ9793UBK_)@w$0}|$5T
RQZpK9f?UG(&A6f9x~n!tBIuw$5;zQ8c|4fGbEgNQ0NC0jQ^~#eZ(lIoy7sPNC7-j{=1K8ZK!++(hgDYZu`k6OjIErCL1s?F61EC
5cCWx_Ol!@t>2B?FSB|`n_K|nn(Pfy?_6o|GVtHc@+jUKEo!8H*@+YUOj`u5Aff|Pd@n8pM0;9(i{BWf7(~35CzzgN&H?KRo~6If
4lWjxn=3v#_i}$TvEA{&TpFssoMy<1XD~9^oIB&(b%p?*_*2Xs7fW{7h{Gje4bHhq!^c9sr)QUWv}aCpC<gVU-jdVZ6Q=`tBXzRk
+-x@M*+AGi$xDXw~RQpi}7)Q6MYn`@3GHNnkmul#5PFyehPv2?{=%@L<mcxYz!nzS8*3P_r(ketBLnIMM;*{cQ10j-P+_z>|J9-?
wvljemN#M)PLQ8`zf<c>Rtfg)#>g8fM5PSbDgCl^cg)#4H4x(a-EDM+4R9X4+*&M`#1dzo47T`!h01uioTFLpD~0^QRLD`ahhfS(
7KFYePGYHL3I@8pq+U67@(Pt*#Il-3~;6X!rV+VegKf@xT$dvc0>8Nbw1-TQ$RZ{|18lSD|<;CYr^?zIKe8SJTyBK%}?HLs%>|7J
kf6ba$;e6sQ<Dt>jv1)oNc1ToH2mFtZsXTk})Ntgb4_)rfwj)8rfySA$pXF9vQOTbYQ@RV}xhRL1d4PGtMx#5Bd)1@<+M@rS1dq^
j2{Z!rKwkNRcga5FVr&N?8f@N4;s5%H=u$dyCE!4?>?9#5H(h61=~~U;yR>8ksSwlh8^KPu0igJSjT8O?wbeB$qan(gIC@PBCLq?
XkHKaqJo9Aw~Gl?_iOHE-%R&DAl$L35j+YJ()cO8<m|ua#cB!Y%OMz4MWyLKq%+q03*dHR;6-`lu!<#2tqk)>4PvLMgrO~oaKE?3
l_oi^l@a2ir_s6(W42FIU0-Zm*49pP(9<2Jz4@bf+rdnYe2)HE6^(?0B(Sdqq0;Fr}k?fk2c`_jX)$A4DQqJX(FIaAXUAHxO<s4u
WKWS!WK|qY&+V3PNx&^xFwHmq7ug*gzI2}jbdme)I|5DY1<{)7)8Gg5!yg-WqlUs(zTdLZTvTn9<~vAH2MgcN5&urB~)hvo`N%=5
tOM3)%gu2RmTC|e`4eW3P6m?N`3$(VkFWhV`L4+6Q>{$7;wNn%`(*%l<3hTK=$Z=-sh+Jw{FaazCy(3GM&ew1}qsOjzw`5ET`P3^
*vUC5f2tF29?+VY%Z;l*|*(JYzRbPuE*wMA($1`7jw64F|m579GBn4_$+gx_l@so<tmimilWF-j^Yeb_T}mXV*5vR{n0z9r7};|m
*=b45<tW#9J0ovy9w<ZqhyG9om&LL0VuXiwVcv7zERj!jL?QPv>n}qN4T#xJdtyMG9?LZfo9`+@2jgD%3MHb@~G-CbCm9Bd0$P^O
y@ylE!I}Mzw=kAKSH0#1t%jPZ~9=)kiNMPB0tU`^5~JSis?QupWQc)&cQ{0RA-
JR;aZ;!_07RN!1)uS0z67q^0~CW`CA8{_>(Dj&|)Z0)kN=``-c=Ea-wdin2RL&?2^2`b>pjHhnT22BcRai@V5NqzBPv!bBOxPxo>
0esC*T-Z+*78JAE!u>+Yvq&#!wC+upa<b%;lH5o{b8G6EVH5Z>0ePUeEObV3`)<VRKeaHjj#*ddTHAXN7h)Z-J<5Ug)~z72g=5;4
kAB8)-G&*HwdJ+nutPxQ#gyRwrrM3vKbTzK`&<}NX&T+d%NCbr#nX5TS|^|K4}lj=J2cxxJXI*;>sSGr;T_p)xDm7OzxEax~MrJU
z$&WGXy^)s&Bp9hN18+mBusU`rbj}R}=jx->)4XDG{c%#T0`}8k5WDwh`ubv4azHh)+C??y;LH*#E{=YxE0U(@?&tjiUmJ{2ULD^
~Z^zcs}0Gk>OEdM;TUY(Y62N$=-7hg@vZ_|lw^zTM0IzHPA##aoRoQMG$fN8W<15bPhVDQ$LldVNn@IJAn)oI@r-_VxeS>r=O$HX
VUwWD2rX4z`8Y~<My?FVEBAfe%KSPTjGo&WtbvLj;F>gidlLnbez{iuGLH#TF6x~08`YNNY#YPacqqi0H&wu8DUK3Qc&y6Rr*(bt
Se=s6i2XtPn>qCLueq&GvPJFKfPxwuE-R^Z8*pH@|E+zx0x0Y|bXH~(nJ>)m9zOGbl=Ql7XateRkPdB`9Y&$VL~F2e+!Mtp^{PM<
>E&6yYLIInOG>*-A$TlL}EHK{{)&&-7EhCsru+c#5|iXw-UE%;1{`SPp5bkg+nZS@}9i%pw>+bq}arRaUyFlSfs0#h>=C+eM!h-o
RcQ`PZCm#F%ZLuMnpmf2qHb{(^Ue#d&OP6DG-?`qAJ+6k779+wf5+LU6CqPBh>v+gx{rR9{5ar-*mDfHxJ{}S2yZT;6S8}>xUur^
@FENiYNe3p;P7H;vHf~Yt2)=K`;c?%^*s%KEtka@S?Jagy>PJ>tn=B+RvY`8={%^{<Hx>UkX&)qC}6fELa^jm0f*y%>g3mcQb8f9
6_)<qn>o!v+6x7rM9_~ugLF;8z`o6QWq@`mCNOV?<e;zsjrWUd1u-^E{M*g5QFdA>(ZzYUW4y_X$DI&rxE-
bs|diI{(KDz5#BPr#Z3iBeK)@#mJgil`QDHUJ-H0FceQ)=q32k|8%6^%j6Ha{ySfe!-uc=B8_g1hr-XaCR}i3K`h^XBtSe-99S>K
O%Q20I%e}{fTYAcvHMh@WJK!d;rFNPx<q@G#)cZU7!oV4Sa>M+l=w&R=s{*ixs-g0EF`^4-@>c|G88|@@JR4V^%{e!C(31HV=|Nr
!PzAJ=P`oTax{3CCMKqJ23BVGr`~MYCmg|zewFj!TPNPf5$4;nvwjunr&Sq5fS`duFJI|`O7!8nUO{(_>*>iWRUz(n7jD*y9oXU7
7wW;`P1)>^G|9b^p{?05=-h2682vw(h&NaUG>b9)E_OhcFmX{g#K!?F#)N+&DmuOMrjEBwZDJmN9r#UbDLFWK<Mv#c^QY)-%8_%X
=7~({cTf=bV>c~FmN67kCM>eM1`@4)Spt{WkkFwp+9cruUJxlsU=^h&wNYd?`cj`1DU_kvExIIq!9V5-ZHO|%wN+JvICfa$X`rwd
MBB`x8kx^pLt8<@BD!&Bgy=&mu#JC*hb`Ux#<ZBnZGn0>(T2wi2OZiT2CYMH%?D?n2{%uzolM9;{VBCbx%O350Ss#I#(LW{9RCzu
!_^1(BOBVVh&HYV;IkI)mUEL!Lz(83vTfuJCE@yw-)fMpRoCB=ehDt1FrA~RbA%$?B9cncB%~kx6nU#i^c=c<tmRkDk00{F1)A}4
J7v5v>~<}%OFZ*#7+SCn*d18`SU1Dd@=6aJNVnv$M}3|E^b*3K-ixG8L$v9g2%l+J;P-^jSs*=+}jOZVh^hYfR8<x{S~~p?smsZG
~Rm3pQp~G<Le<`<FWmGXaGFM_xRzX+GulPkE;Vdp4%kp%W-LU2H~>C=XFnu|GXL!PmB+=)VPsj0l2(1+vB{|3u_zZBg>$gtudZco
s{<r&PlAEoZr{x0tppID}NjL4L)e6yObX7R&LgP>t(d{YPrQQe@t*=;gDoZkg@xeY(&#jvxpxnvs5!Lx7{qh3`aKv+mEtOHjhzOr
1n%~!P7JnUI^6#oQAT{eaa#F^sW}zQxak^sVhu1slNi6s<dOAfSYM4I^UVw;XPosLy-i+I$gQ!lXPoZDD{KGZQUx1qJF=0gH7^$>
g9$0NzCiCbgw{h4=U+2R&(9&h$2dV1=Reyy!uDya+5q|ciEb;iFiV!>nq=g-ECS_=N*?o!f0=m5hU!9CTXbbNLeNu6MU$EgqIh1S
-JNvoHeOVJTR=tbvz{0F-tK>v$>SDWrhgdqVFcDcNfDKe|~}Z6|M$Gm2dQQVcvMTYK1aUoS;*P$QAE;!_;#0D$>?s!TRhgzz$KCA
+gG}m^~_16{u#ZyzG9r4OdsYEmGF$2VqLu1~?v#)BDC2D~?-_>RE*i^DOn6D@ycD{!y<u@|XiT&-r|7clQ+c&YUANA`Gf~5~Je}L
&DH5-MI3mCFSl5Cm@qz76i$L-EBSxoUBi`JJmLLPkG&LKQ-hT5B^j*!`rM_oY;`a-Rvq>rn%X?{V?#6dVc^_@nh<1P)yS(4`K&di
#ty>^4o$OR;51Sw(6El8&tcQHQL|}RYG4PTbT3s_aKAw#oN0M7>=E|fci>#lD-?#QFeh%-77km>hz}~O)Tn$K~>5XtP$WvmqW)O)
kA$(jRMRueA{G$1bak*)b0mS*%tZDweg!a--Gsk{69=xcUTk6*PY!>Cj<zD-a!EYr6_^~5Jid<d+)vXUK4x6-d+_e_TEucEMUO`0
s?~c-b+GycK6$1Kc46Jhlu8xJLk;3=iHfWc5|cHwbP+pLTw1<QT07#Dy+oP_f&1yTn<d641XV0rx7Rs*RtU&9`GAVTu+5&&II5UR
lR+wGiXG&J)fZVa=IX8<xXnLaF_bCt%ll0)O0_4ppmNZKAT@{rW(oR(E!Ycm%qE83y_xzz;R(*P9t^hOG%){YXP{_t)B&X0ARekn
i}f#ac&R*%P0i>b?}vER3lMhA6afqR9o?;@KKFwReSeS2B=vJ|NSghQQH;ez-8@a9Z?ffwow*r!hhV`iq22U*h#|;zFn?gN4nZ>G
%K;M@p&Fk=Z6T(8~M8-UlwKa+WgdC0W00TI+o6lp8X>}fy`$zSX;<FitECCwdo={KNj-
BglzkzybtZq7>1f;-sE4C9qIh+Z5tAOOZP;xS+f>Vv4rH3_RB&#KT6#qUl-Oa-dFNrTe)dA^SV(HM(3v*o!Dm@`M!Pn)Sp)UEFGe
kES*Wv`KdIPhzAH~n)$HWi!Qv2vPPuh4q88~)y~sM$!#B2D<U;Eh{PBMOL??@NXdywc{Lu&n-5~D1i#mMx(y>Gw0>3$ST@oKS!VQ
?U+p2lSNVQI(p_o&bm8J*T;?oIl;JC`H_BzdP_AXr`l(lZ4A=p-Vpq`zn)9Fnk!kxfY5ja-l)2wvRT;em8s=F%26-$9?4tE^5e)Q
l&mGqpmHFm}9ed{_L*(B*T0f?K+eh}#KWsC)+Kw}&_NBw}dw-tN{#HBj@J90@M9SG-Qr?!4wcCMzO+)+Js0p@nxpf0W5$XBKzakL
n=e3)7w7*>%pdGbbbRmB^e!J#&`N#4%mg88ozdgm|;sd%qU?cIJ*w6aa!D_R_X@6VGjPc|U@tR8Y9@I)ZM48DshSUB=f>yVtuDz@
p?M_BS*&KPPl~)PvZ+4u#&`8xerZ_iBW{emLO?6ELw7)reoS19OirgK1cU4{Rt3yYFC$8X%eLHN$`oDw3s{*Ep51!m9zJu)-TLj(
~cSc<hFKn_786g}Rvft=v$Y9&sA=BHUyWgH`HAbZWt)~t-F)!+=mPC~{@!~sm5R1G@KgQ!)R;q8kF>GP8KhT%%uY6}1z~5fafUmz
>_(d2?$zWN29W~bAFnye)4$)=(N5j{BYHsSMQ6k&!9!WJQHJg%?R|VCU{xbv~-QN@<Pr%PmEo&pTjzPT!KiF^hoRaSZbWe9H9L#Z
7x=`{>WJFLWhQta=&`e)yCLgN>PVn{Pt<Jom765#dsVHNxsH6@+UF*3N%1K{G!q=m@E9B#;^UUz!hSYqfRLsu>4pd7m>oaeA5>?g
<D%Fm=?Jhi*JlbsQj|VP%s(e<O`+ejn;r-F`5$TOSQ~a3)h*b9SUCynkq~useaIXX0H|2ez&ppT=6X;akxgp7@dd448@<U$T`ZjJ
B&uK=#nWM&6S}+?24)3eHC4bM~V&1~Oq!_{A$}r;t{00t#^O}2t{Q_U+_JDLHiU~jT9HC_{)S>7)&NV`1AZC$mZU*1fvuuxOkAWp
b9JWo(WOa~b*nIE-K@H8BwKeZKWr&NNjCqfkD#D!;Ia_pr&C4yX$kOz?EzhD)urR}|Lu`k(Im#?{4chheO}(FGK-+?<ixmrFTv^(
B^8w=q>fBzhX5YSBX1hLf-lxnZGuQgC-n~eZiT)e8!KwBxDY;bhd*rued&9PW&d_@;J72`ep6#?EYe?BukEu>??ylO_D)$=E@@Bu
`ZmcQ6&Z=<evE<1`+BY>t;vMXN{z5nVv$levncT(7)y?T$c#S!kr9Q77uN0abX4WXCo8D62(dGDDRo*4XgLqCls33&kFUZh_AeL0
~AK3Pdm)O3;egPv1iAE+eXW}byTV1vK8g_uO3Ky_LI=uL2WWKhSIc)rD%M0R~+Msj1rcu2`IS^@K7WAIYzQL&0jCFrr8Ddf0HN)b
C(ZS?$#;#O$N?vrZJlr(d**c<ze|hvt?<K4qNt251lo{z)crD5en&T+=@Mhlt^5lnUg5GOFxSWN8MDvuwvyH8z9_M)}FPZ;MN2D>
@?Qf6z?n<~jtp4}Nrs{MXtN0>GbzhAa9<2KGJ?KNtuW9yALEnDAhJIyR$*;8U;O%Z1WO&ym1)IhD#N?RHDPHS#xO0i#Cv+*f9$?%
Nof{2#r~xaB-HLL!2z#*Xu`Yn9X+Ygyk<-xm`W09rI0-%xMrv11lYS$SLwG4`8R_jeYzHW}APe;yoBbIlOb3;GX<RPnca~zGS&N(
xfp4vUdb9c^H(t$~HQd&8F|R6`lthbT%uhe~>EvT1b*T_O8`OP{pFH>ti`uC2!}!!zau))?ZKo%n0N69~MF4!giy*)?>hGi0uc>p
ADYb2^ulrL%>33mV_rvctr-!+mr5fW%W;3PTT`iP;KQvQkrgE?9?k~98W~z1EOKn!?S;?u^Zc8bBSP|YAfH}HzL*eVr#H)WpsW!W
v9Zqd>pP5riZcm_E@4co=-CwMoX%yQ4A5T4<b%AQxHz|DgG#e;Cux)z=zj7NKF<DT#lWNe`#7Ro^J{X0(%a@A3pyR0<eW9UBwv;+
c8aQ5ppS*MhpxuG(48U)@X#<w!p4QO$@5EsKza}{f21mgB555NTuTuTjN$216A<X~m#=q&L1m=HL7R<j@zsDjv|2u49{y%d*eg7H
;^PfP%{0FJ)`E>rj$YB02D?TyREinIU1Tg=nz(JDEzY>S}H^n(zQVsL}9fA3e2FW;`|79f1e~GF|zaN45x6#4;|KRQ+==?8lf%!k
d=Xbj3VgA>VF#p=$)6D7opHaa4ze<lWUoyHo|0OX0nhE2bX#JnQ4D}xyE)y+$1oe+dq5cC;Z2my&e|~SM|Kq+x%4QTm{U6;4^=}r
jQAX?E<1N%bE25?-V>{G;Q6<#>K;;=Ot^Xzf^?#QuG+CpC`k%yx`k%oa4`}^6B2fQgW(d-NL;VLTp#IP4<`T62kD*Zi)Aa`!M^UK
%KXR!5St<=m>t7*&`rpGHh?r@i{-@}m{^RV^8)*Hnp9=M_iO!4u%!m4~djs`9x0aO9{y#4k`u{I9aA5)$`v2pH(EmxvlziI%1u@Y
75$Umv&&AOH3sRu}e=D;S(Eg7|q5nrbo5d@?0{!2i0s4O~cM_lW|Jgj~|9JZWzNHHK|8h0-|1qEhq5Yqwh5mm?b&cS5LH{r6g8sj
nxss&)U#Efof1dn+5Hjfh;VS6=0_`}2_WwN$=>Ibf)AU>Gq5prBLH`$)3mRzu&#H(1KgVHVOo;~i|GjU}|BY;lP6t~yd5ec8`iq}
eSc(0x%i{l7pTw0JN#ZR#lEnVlS@A~e8)94eppbBPzmTWmQz7dTABXHS>J|FKj(*b*ZUus^<KDpEV&wF{BUWc4e<o7x`UG`KH5(X
+NG~K&R^iZnjqN8X(F-Q`1|XJ_VJS8kd9Qj(Z73Yv*X^WE1F^nS>sWiKbAgUJo0_8A*<6Y^0FVD2uBLuE7CDSX^#6ZdU=~P1Y`U)
s$mq9(c(^G&mTA^A)>#k7uCb-Z((}G3?U^^B3(k9J8$B<LdF`?u%=6|z%-!$)Q<(dK=B+e4pQ?#!DfPdu?HdZIpD+I0-Zyo*&D0D
;npW`C)ND{kYlG-TwwuXSZph`K-&SU?oRd>dw(R&qN^0#>)F<mt+b_4gr|<NPyY{Mif6$mwc4$7bPd!Wh97)hm!|bqixI`1*l&+e
myvAy>8b;=IKc#jw9tpg02WkUVta(hG;77`4>k3Wb*iG!q?4GfQP&hV(Lyv{?N`eq+&%7t<;k?hM(epygq-2Ok59U}Oh&g>Gjrm!
<xcdt`%v!dp5$Ou5C2YFLJ_q?PY}y_7xYMn&bLiw7ZGBBxR$`%hh|Tan{R=fp#l^iua{PwcHC1>o*VOZ6Pg;Iyt~iyJ`Z99+tQX-
}k?DhhWAG#TK&(#xoqWa2#owTJF_CtW))xqrc*i-*0?l$9&O02>LrqDHY6=6fpHu^3$i~SG%;4B>dTXp_?07vKn@!SV;k;OJ$*`V
zU7X>(2b<`5A!ehuHz)UCPOpKO*<2d)zvFkhPkXwyGyIWW7dm^cRnNTR?rZIPS^U^!B@r5VnX?Q(-Vmcfq!+g_|F+s!{ACAT4X*r
FWHy4ajqTI=Ta~P+Zc8XCM`nwI9j0Lg#t;3|Mef*5^e#_>&frv&&YHFS`?3>eEPf+$w5id)OP$uu_rB^F;(`r<SN<3cR4bmN5w^v
f!m*R_@rs_YiE=nrE2qc8d7tQZse9&q+8fUMxq_Y-Vm^j^dfkJWlt9d;l{DtpCc_$O9Ubdf;*s$a{ucKX{=}woJV*)rO2<5^#lLT
ontAe!(x_IBU7;HLiI_J7UjAsIYQutR`@1#w)y-`UU#WG9wW3s(W_YRp9}g!jY}f!S!fvvc%dM$%x}DPlO5-n@qI=CjS0ePhee@s
r72S@Z>b?Z9s%e=eJ@%TWXKbAcjvdoQkEQ2r6!pw&83^aCucqgvF?+x7!Q2@RG0!ZfG56$`Y0{Hl`o_~M<9qUZ3<-^#rRvG=oSiV
gj&42qeWKgO{w?guuM+|Do2>82?_~TgkB#@_cdQ}IuLbeH`5nvY$?sns%<n~3PkwKr;}tz)6XkHMR!)zl>uQ&}XWpm1;k=(K=y~a
y{Pem9Gbw?XO)F{4J^F1m?a}YP*-*cvq({F-Zztan=Je?Ir6<&{!R#LWV#Thh^PPJ1o2`TT#q>S;{id(i2Y?>^HZ!4qW!(SO?@P2
tznOZdU%g?EegiQptY_?aJsg`&(qn1gC>ho>uZuIB_h1t}FYP%uC--1ZuYs7^TpDwaKa&#Q|M%w-W9ZK%!+ZRhl%y3TwDkCMQ5*E
<cLRI;SrSA_Y$|*Fc^n4)IohnppEt2*spE(qf8N1@{(OP^zyACX?eXW{Ea=aV4SW1~pZYSpXY3&qjt$|^W9hztNPFfzQ4i;RK8>E
2?kPh&dN9ZOK+NegY0UgPJFf?q22K}`-E>a;e$E{6s=#aF5czfSUJ(*vJJ2b_t7LG<+Ufg4oZg%ZS+rV8o%Y{S1;M6v@!$Ufz!`R
w+Fws?Bqg@Js|Vgiewr32*S*T~O&L9xJp9zj$!NP+N4~saTbCR)qRx?&9C7^lEAjc?@Z+-)X|n6NZxbR1Rge<PelL_(f3uZp10wE
)b(cb}v<y0+|G2bo^Le}Qs<EPIWli`QE4@pr=n#0vel;UNuV8HHY_&Q>j2T>GGE2)+R1;-_H1n}S$7XNKEYF42<zvowCDunFC%_N
WU~tmtyW@f2Szg+lH7je1st1lIewy~-u6yO31#zy4hdAkXB{btGi=di&uGhs9SOn@N_K`maxi){T9p+z~QW9$W^;yS)hN5kwX7zI
-eG%zCi#EqyW~;S3GIb%FS~uBl9CMTNZa_s&4rjoy^BzfG7wON7CdqDfeTbc_?cnV(K&1AgMhq7<3YpJxnhgTl4C8*gY_>V1>79D
sBhG!Y@3hjnuO>}*eV;ceS}!3ssprU3&G|)p99|OtWTfOn&f66k4D#ia>bm6DkLw%}DO}IBv2Z=BUjH0aV)nK6&Cl8t*N+hAISYu
BY6KaSmE{1CVFx+Z&Zn%|M>w@P$gp%Rnr+Y*eAiZ#V&CnS^{qeId}Q=^i$LPH9#PzP-t;&4i&2-rFRE~ErPCPV;TqF8>(n|@@}lP
G?-Sa^s<N6F9l;6D>S{|4%9muD_!XrcAi1SW&TEL@#W!PSFbdoM8ptOky54wu6JM8&NEa_}`hIa5DM@x+FmOWT7ivq?@EhjcmkaZ
rQ%3rdl6@A!@?B;}m~cJ!3E_H*z8ID!;@Jkd<ae#3GsKx|32_2&i>kj&8vxQNnfO@9r&H&;()4kkeb1H6;CO3K7>~k6wu+rA{aad
h)|5|lB^2gnma*7n?xW6urGH!=3BNYT<k6%2vD+-%^pi=X^_k{Dq`l6zS*uDQMh&r3er@42-WmTEDc3}B)s>F#P~xD>Gd#AoOJT^
h4BCKwT$*bJ>+^mStk21+cLN;z=5T&cnVcI4^M1<^=KXF%AmM`{im|1e{(cUE>-pLpu4i!8xw5M&Z|(B-QP^W4#AzmkI03k>0N^v
Vx%@;mmn9L$sW#=Rbe=riY_n~Ifdk=-Z7p8P<pzvFP7y%{#qlB*Kv(dM@U41@Y#wJfIiq8Z{)*MyfN{Fe#xhiCzy(eCQ|?V&e08N
95$*9?T&H(2Z8`*os$b3cjzJxn)<GR5F*|r$x)5pA!x6)q&0&3tx?p{xqt=){uT8B(q%Ue#^@DkLwt;ysK@{dK^|9D2<)h9_XSkk
07H~aZHgC3l+vPxH>$eu4QbL?d5r~sIQB&vZbRp=z*U852N;}oeoEHrA(~!#f$aGyi(ieM<^wy16KPM)*-E|K{<}=N77m+4*v|tN
2OHr#-YVsUXy=~iOX|=p+!nrfe{C+FcyWbzEcb}5YHtSfuQ|A}Nx!=r!I=Xcg>L}i-wq!kjNp}0MqO=VF)+ZZ*_4!MGn}xM}GD)p
H)BFX%yt6nk@68&39+w;8yD^FEf(owZVGOQk7K>D#C#LJ35q+^Z0^*EAAWo_^G5}agZ3@`b24$-pP`@E=Gd;5KGw3e8x4{B+6!Oq
;er{F36>J?VHgvv0V*P941Q^f~43>33U%H$Jed!e@A@;H7$Riv1MO!MM-
VrI(`&C_GyL*>>!rFf~-cClLj?Ns1I;!S=ZBd)w86QEEYu+kheG&+)&wGr}MrT}Updy>_1SQP710Ux78!?~R!nlZ-tD^;blyE(HE
V!P2=oxey=526}9fgdRL7X%75GMeyIslk#4!}en0E6X^#{jUivTeHH!q5MLIS1I{=aT}(>%4=+sW<-<+ibfnb_+Tw79>0rw@&#jp
4QtwWd6;7kowIRLdKtd7-D3$I`mkfr*0!>yTKHPq$;(`B9nF5ez_ibKUBIlQu2F|_{G>SX8!(~OsWJkdn3|SR*TbX9(q4mIwx;n%
t&d}n=^WT*^9K;17^o6m$=UELNmu@`z3tJEopq%R<z5=>ZYhTw>r(br1|&bq4}M&MIQ%WYp&4TWx4Bh_zDKz__Ej;uM~W>lxR}b;
r;$rc5?FDa~VgpLp39m^K}jSy~0OW5+_{6>HCwojIGu=w^h{t;~cH=w|cA15?s+888pYKGA>L%+h!s$h13bWS{I5OY|ZmF=c^P7A
A7e^E8Po@w_9<Oh9T1D8n1C?SB>*+%FpyEVvIPxYtC#xQj*Y+-pb}tCnfDclZd83{#j&b2O|A60sM{oXi|bmua%cn9#=o*uNkScI
8f5bSbwu=<Y1dmoo5HBe}SqLb24LE^>FX?nW+skj7IQ^Be$Ec=Oi%G2`yRyB<;U{R%i#|dQn*Od#-(`%JjPK7UqVxf{@NQ@?L8ql
WnRsUn)DH-8kU2>o1EtT8k1wJ{@Intw%&F<)AM9x#v9Vb#a1F%eLW+<6aZltu2Q~oU;3pWBN5^;>O6w#H6K#5BoK>jPA<4;`WYcF
TY(A>RN_ubRBLTc_MApc$vjJVV{xl?LLPCKAY}yHjF!O!)ko#8<r>?LrNy~s&h@2BP9#7Y_dN6bcqdY%J|QDh$|K|qBOf0HDk5L+
ZasXpOuX(_3usQOnH-PEcG}Yqv?86znW!Wafu(z3N+2DT4OZ3Zrwlsrb;tbWIqEIKS_TDt1-}PBN)Tf=A3N(8=ZaqROQ%#c4VC@K
t7;r8N&>pZEWjl;ajcz>5x?a95D|t6Wp*fHuo9TVYA`anJX#Az4|w%l9DjnuFj58o)#@eS(hwKg`q1xcJ#V%<&9ZN=qA$1KD;P%=
<F)Jt=~%%Gl9j`78X8Jske<EA}sQmGat+yen_^}bX${Wqg_cV|6X~c?yc;SuIB5rp%Hz*M#nd*EXEiuuziOstkY$iS%32f6%Q_7!
Si$rjx#OxZ7<;-FnPpwK?~iR%9l0;HFh;twVV>>4QD7~5RU3Qqf+n(9mT4xiP8PUIy;B7pVxQ>@#XG@4yqK!127nwiWC{1vD(X+N
!WKhly!N(<}AqbOB<BTH>mOP!>Ze^nXB>(t<&UNxVHvbmVM^0eDhv#OR+>&sY?3#=AT1&zI!J&+3xt@RW%FQhji_&!)pFH1iHNpJ
<_U=-i+-FJM8i-T5Ged>JDhiJqP+@JCNZ6KU9X{u^oD^S8hJBX4=X61*!=JFD%M&Pt4Tp{7<ughMh|0JJEv#QuC&MH2Z`QH54fiS
RCXz6pd^Bs%q?rRlSNl+Y&{70TcN5bcl8xc9HnjGL@@TW9pjvncfFD7swA_4fB=C7P*5s@N600+%7Uw+1YI7T41`#@KWVH{ryHBZ
!A`#RBPp3EWxT;5o@h)a@k|c;g&hNf9=YSSt*D#T)rq|S<vX>M*(%ifByZV$@l-_mD9T3G^TKG=u3p!e0Yl)p&n@b%Zd>duVv?DN
0>8IW5L+q-T&@bdWx=E1ya(u`ezZEfN!d`W^8Qvu9fg#l|HClpbg;eBV2~A<Tc6i@n}vp!O*%fXEEnBOjeH7e^foH#C+Na9#IA2n
7O*^#6;wY{u*Y<IRtK!Y4t*f4*f{xI`StXz?+G?#5Cj;x)yuS_^9)44Rx>}9PyRd?b3AA3Jg)7XxPe3W!y48+~x{+-fkf~8{5o=2
>x1+2)xn9Z~sIQ!`cs9n^`)-clxtQR+%%Mm+DRB^VOe+obikgJ0HBmcHw<Am^;zX<3`t2;cfmN;uWFFQwNMhr?S5EwbW^;DXyCpF
*X?=(oV*t`cU9%kSBDLk7K?gjwojPlrv3{EqJ2#K4C%<IumjWa~><2Sg3v9e9Y+*wh9f`H+AjA#$X738h?tOX6?hc_=uLN_QgQ1&
({7#`Y>{I)#x7NJYUZ^tK(uTTZ$bDMdQJD+Y8#C?Rhr4SmPT?ZM-<kwO0ktTsy;}fttNvw8C*+uRbQDUG3TmWijNWtc!VWK{acS?
6~4TT2y9~-TAk2a~(Fp)^b07?K2`xG+VuBHo4Lak;-f@)ZnO{NkK^Yw(8H%ZF8Swnped+auO^{umSc`tUy1c<Q8zT9N2Niy}3(CT
KBubd`#Tn%prJS0>V`vQ=7Bb8=Pkj!_Tx9I-{&VfPp7!^2yW0BBVb$iC@4qQxCxu4Z)6Vv;hx8Z}Bu;Qq_{K>v)FyWAlTh6WrTOo
B{`TZf^ObYiVs&3^z|h7{mijT4!GUCFh3FYcq^qU#|;R^Bly-&RB_$4jC*SZsa3oU%o0v+GmR^El-HqSN@0#?B9zMj#`Bf0RuzY5
1a_O<C7fH{yHl3V4AxZ)7`$99d)f}#FR=rRn*d6@2|~oaqBv+Teu<0T<cjmI_NWkNX17@csJiiG@o=_SR6Od==``*5&4HV%zv-(M
5N1jytJW@E?Z9Sx9VG{3-14|ogeG3JtF_!evkC9IHmWfK1L=n2!rN7d#r?vT9cQ)iR548GiHRigJ$wG5{;$-Q-g!*=#C~;de>-&2
+e720rm^gsCR15XrF6FDL3&wlv5h}RlmVD_u9(&W?;a2h^<64jG3%9<&HXWvy2tQ`1Zaj`2N@oBWwQ0j#cUjzb28#b=bR5&ZaL~r
(b>VRT&CNNoV`k#-l7M!ADM-S3MymXvgZ4W_1ka-wH&!X(X$ZIu4gKdFm$~Ga)4>v-;j&o5`vUCni;V*q<L0(AM{QufZW@>s=OMc
hih>*BFu#mu54|%GLupAkvFCSHI187}Gv9xuydDF=#vBHRciVo-u+(o2encnIm)qjr@tp{2%yw-8r_9agskkc~iw=X0*I>pN3y%r
js}rhCM|W>uxiSvvxDzw;u0w!uu(YdIT9od+hWH=FYT?v2Fft#H`U-6`lCa>*JXh;B{+Eg77M9MS0Q;gHf@z9_X1_q~t(ZQp@>%v
Rt$D;;EAh%t>yn+l*%~-<f_83}+oJ?yp!@+K2f5Aopy<5K=<gr~c#pZ7TfebvABOSF3JOf`ETpzUET%{p&-2bUk)_ZnMtfcu7CN@
iU*in;Ex`l&IW=*_Z6IhfLKTtLmL=Lp-VGDCXL~<kssNkpS-_PMv~L_R~TiVUM(8<UE+rx)Al}veb`=C`~)-7dk_9Og_4wt=^mUP
!Y<}cS#YUW<M*Qg$SH<Lp75O9h$;>P3+i+YGnNz6DxAsGW@Ri$N!t)*O@Q(TWUAV<jjCpb+X;4BCFgv8{Rb@+Y5?LyL}($)POqN`
u61qH!`GpTXta0_SQd7Kjuyzv?9|b=!EmgX8(-Xq`xX>KeG5i);jHelkoc6HPS*`U8uY<ysv9w0XTWs=TY#q`dn2^VPaid@A1rY`
i*v*Wk*|@Lx%_-)U^e2Lv2|5kXZBxQ=?Nbzbj7aL)kV}`|Md(exfMLnPEbFv}&Glhq|_LHj!zxL4J}M-WFq0q}yz^Sb5C%0rrPEi
0~$MwKoG>=4bg2WTh?)y{XIP_vr|AwqP#T3wWxAGx!GHb~6L~zBXU!&uMWyY*om-<j(AKs+5#0Y1(Y`pu{SM{a~!~hrHQE45QVxr
$i?Pq$s~&j>7S^yU1D0UxneUE6fQ^`QL+Ic;~zrbU3g}ZfQN&V5;I}pCi2TU)gxukDuBd%&LNEAD0e0H~5y~klEtaKIG|^5g4m($
lreQ0@-*+j;N-K=XG+(3;t$RWoNm`a#aJE$`vR#uz%Mrvi)Sc)kuh0hn&+K?A#%{uWdH;MRzkxRk_$(?RMS;)o;%I=EbfkF%}UM&
ENtH!8Yo?BTrf1(cO%vN+!~`Gt1%=xWrHZc87$iKoWF6H3s+`B$b(BFw$b3`iH|>hozQ3+-<=COAhZj<5E*^aOCIqf6?ZN%vEl2{
xaV4%thZ+-h!q^u)^~8SWYi4f7UNV%ClC64UTkS)EhLGicO-$70y0-rD*00u3AujCE1|sXOLTT3lnD-f4#t8!ATOy%53Y&`WAH&e
-PuPe3I=VaR}xGMyTHziumc;i(skRi0q~P&eCB+kV~Db-1Erc=nm{8vI)&3cB99MX7VHQ3$annLH5a>iC&R60STgz<wy{EMpw-}f
z3iU5PIEy6jy9F9f^A}_G@-=mdRT5YsjD6DsD4#xZ*1rX;7i~VYywmJYB8})L9JRA>&(|6r@>n=fe6d3$93Kdm%84r)gQ^v%x0(P
9Oa)?yXwfQz2i0-u>7#_LR%lDO=d2B-Hy|`omtfRcpgc`j)a9MqK*4En{4a)a~Mksmed5ml<b49}{z=SLsf(fnCK0PdonDBb-1H;
rE+00z1LJi|$6+^;cQJqzAH(e-XFQUf}RF$86+CHnM>@gd}Tckc)v8`J5<YPa{65Jee!hOGPiqg<uJK2b3eTiI<=SwMK4{<Fsm35
i(ihYgUC9qRSXF2!XPU7^QE+gBfg7MD<bgpQb^-!}?IyBJ)g-Py?%u;G7PFPM37Em2VemLfqT<RfA6@?9gl|vb{1n*WKRGZ?mD<C
rR%URYhJ0vi@6K)}mNn$r0xZ*S&RZAZz00ez0Jr6kCki;dHu_l-w@WPpZNAsjJ@pr&3gBH|(9f$o}h(@8b_$NnLtVe9du2<YI6{u
}*P<v5ohSH4Etv$~lIt5z1FO6;9&LwuRsu(TpW%{aG(aA@eS3i*MqYfi~qHEp?_9ZNfyvRBW#9f@UZF1DQ%16LT3&*xgQ~<D}|{X
b-cM*J#=wEF|xdPmNYEJi5FDm|?N}?vDr`d5|gVOLHaiQIX#Mnh>$y)m?2{{L#zqs(mGXE-G$?$*5t)!4bDIf&-#n2Y>hJE55gLi
1>Q6MBLCnP<-4cOuTB^C2>y53Gs}a2jWHdK*;hz3qly1JVFHGJt2FGlR^eLTZR(+*4pmJvApem@`sv~C~g6;rasmh027z&9mE`0^
g-9f(Q8zrs|WlkpVT>b;>WZaqq|#O`*L2K@8z)M@xK*1tDue(O<c555vTuWcb>J7mBm{iH)?7qMx?8A0)lof*`}!>e6*IDF1%7d5
V#}vu;KVEawlVhFsqzf+HS<^1F(Y(0PYZ=`+A9+#)oki-miq7<^qu1!qe1S!x+DrFopw`NzySU0T{#2k&XdzEEho>&#_)rG>&t8h
=Y{SI3Slf4<MHxo=!JuE}i2bm)LnUm+|d);sMzEP0;-vPWGS9)=iSZw<xCw01$jbq&W$FfwSmXz@bj~VX)rLcYKr%?dHwF?1qOLy
MnlE;_{zSgxPEMu9n*t%gaxrL~qifz85Juqw;mj%bosnLtUoP$jQfuSOVqzA??W(nj6R+OH-{MsqVO|UdX+SUL%aq=RO(w7Zm?_s
HFSWl@2sWUt$D67-~qZlBF)A^{WevL8xGi<E$wJ9fM;8W6Z+o7!b!cQ;1^;juz247IPquYyLD2$Yo_F<bp_xOKC2m49KP0gXUuF)
^r|#(23i+KVzyXyn24F9RSOk_nH9^e*ES2@L=n*<Z4o4@T)N=vYy)WzAM#AaoeVZumII9gMpWd(uRi*YMp6vsG-
Ht*JYh0@d%OHHMKr(zmRHQnI-d|rhexX6|U9t0k5eP-NTrLEG7H0H0o^jc*ApDKNMTJmew!uqy6Tf2nSwy$>{z}x`=g5dmRNpk4}
OQ?Bu_0DsqM~lp+}8GI0vfG49G>jNM8)2E?(>0^&GSkB+2qn9PMZ1V3pUkP9M(Tv9Db3C*QO1i4J=qPaBk;8pWaPAj|f@>IB8m4j
1whQ9L!;BjK4QHrxQc<4Cww_k;y{$8JWi}RymJtp2qq#33)f>}1}o=@`e^1o>Enz^HptKF(^5cqLQy8d+eH(2Bzs@+uNCvr0y+*>
+emVPXFT784Kg3Mz)(*H9$qzWfEL@RFH5o562QKPTy(~8}rD&dLluNLC)W8{K))NeR=O;wH3B&@T@9>z$pg)uJZMqzXeH3DO#bkQ
*&4v9O&VcD6bqH#2OLmXL6G!Dq+dOyfzT>i5LnhPm`TrStpT)f*`?*K5ivswgkST*i6dBUdjA}@#r!2RR>1h&5?8T``2Y<1}}?GB
;L@uB+`!IqZVw{uDo4DZ_VN)>|>#f=?vo5LA3oo}(}Y-4_5LjvoMY)17ZWo&VQh%LHqex(0G^<KbWPG^=9N5NbWZWMr2;fui)bfI
b%JHTqJte5S5d^yFRkDu$lVs((X17N}a$2~(;3B#aFvDz5M&}(6gRb&!L$2dd67?;&_42a{s4&u0`?vT?suG&HzeVS+-kV|1R<RW
Pml+#>nhC(jmt7$H*`@5V0C=Z)&1aU0NS|wi-2tU^VtEO4_F{VC7YX8Z;Vxe7!Wp%iPm3T>IhhjmW#6n5YU-xH%PW<4&4^hp6M)a
F0!59Q?i0&u|RTrq@eIkR9=nf5YACu2q;i0C^f7|gH$TxC6+eNQ8DAa5487vdj8=FqvH`FNa8m&Z5Q7bVMh`Q@^CJM+URGq#;rep
Afqv85Fd>CUV3S*pCmtu5`s~Q;N8lYo99Dywm$CRcCJQ_zRfH>G%8VBU!couSb-%y`Ub6M*Sxx{zUTu8}sJpig|`gW)IAOE#q`2v
8#ch@KYJjXw_G?{fMOWpNJ^ucBx{#AG_Q9gS?d4#;m#EzlWo_OClz^U)Y>Hl#B?6tfl%yU{p)B@qDHy9kT_t6ycwrHlRQ%GNf5*K
@9C-IE?gFHo`Ob61GFeV71Ll=vTWtQnPSo!2`<Hewqa*iy}(0zS=FWCVmP%Du|Rxkm0%ZUXdBN!uI31bl2N<hajX22NE7##!RNK`
-^a=ekCar|aM9M{=24#*|6333T)oxX<VV&4Y2EFVmB@v5l%4uI|RvEBEt+)Z8=Qttu4YWE>-unQZ!f4p9-E$#1H<fhobd~N>p0$!
KWzKY$J5h_2`VzJ9D>Li1dBxsK4j+Gp-SZ4TIF^aRes+NPar5Legi|Y1Wo&K*W%r?$ZI~TCEA1JeJV87H&lp7Nb%5+9G%buU1aBj
~>B7{2qbgDkCkmtMgasZ4#@~Qf;M6zKQR`<ex8^IVFCX8XJ9?qa+gy>)lF^`S`ajbNKIHGuuR5Xs54v1sZbQ%ZblHD6}iE2!kOLG
whLoSV5X)Z?1(`$lj#&X4~OjGea{aEpmKsWJ%uk*!IO81KQBYVYSmrLS#R@cRquN%Z}g2^GjC7VKG&s-0=QaU=6z9ET}Ov<LLxD|
kr|KNu?0O;)aeDeNc%D~%COy81md{>i4Z&^$jDOqpoC5rs>s48^N-LY%$FMVWIv6%e9Sg9l>W(^ZhT|=Ijh7{#+t#0b0E`Q!PXVM
+Kd04&DYjprAsrc9QH2nEFSv1FzeLwWO_K>U}K2^81!p^AGE0R%Xo^q>3(OW;JEXw8KV615cv7ft8r)fFmbj@U{QL@VCpVslOL2S
L&e&yf_g#q5)Wd^eFP>%~n7QvG|LLKJ1cnovZ`-N?qK389-dTjg*sS2OYU<>2;l-{rsrR5NWf7l#0X<7U7tB{d-L2p^g2gvA8Q>r
J;2!H^p#23$oYf@<rfPCKZE#1YgM5K=rCLIcKCnZG257Fr8=ByXUj|YiS)@{l^mc#bm%8z;CW2GLd+s{MGp4$hs^sz@7Q!Nl_(w7
fo46R>8ZZPCxuH4azQipvVR!%e8uka?CKl-??*pqX@)i;_C!t`?){i`z#hH5u4vKn>2hl16Lmd?_ApI%sG6#txAuJ)eHR}o>;R=3
-a_k8=t%Qp3s<DW>v1(SPmlWWHt$5g&s`y}|=!`G+hQCqFV%cNv{F{e;HGjYt)M=cI8N5{CNq{RZ}XhchTZ#qY})`qwvQpo6GN^@
2$0U6bq@H}Zo030d+V7UPK2!K;50IB&aKhhtf$g)p~?DG9qb|K@0<%g~_xCP<(_l2_nq?S6>2m1{QS~6@z!*KH{#;Hmx!mU-II{o
jf;tTPncvR^t_C}Wx(Gz50jAZUH>?2p)zJPEoZ6rT}CUjKQ5A7g!dhpz;DEw^oe)d}BbI~V-wW3$Y;9;(8+s>%sIP;MK{L1Zbjl%
gs8&VMI_Lpmiu6gBC_v78$LC=bFh}+S#2JM@3YdowvUf${eL<+0!ee425y6Q$`TdChMV2<J{16m3yVU9@2+#otf{H$+f^MWCx#i#
{Q;RYE+I+t70jHuSw3BYtDfNIm20)VOBRuynH&N4ps_Kj&$O|y(wg0ACc^YrV4!>XQguE`QPKCK?w3#{`IS_TiCLe?>^Vnezr*m`
x7W-vwy&Z`BWspW##D(#bo65U5+JcHCPZ7XE;(RLV^87AvCsY_a?xYVI)Lv;&Vko#wi+h4P`CW)&nzptTJtEhamd5C`i^N=hDg*v
M4X!T0fK^@uhiZNP82V`8T_F>g+GO}{IY7DDxROq2zbk#kv7;b)}9p<P=s8B6&g*h75>ya~^BXiC)%V%83=mNG*_{I)0TC4gkq!|
IQo-+Rj`g}tG$`Am&ki*^Es0aGh)d%_xK|Y|ra7VBltHytURp7g>pMD8>nl+4NQNPgUC>lo&(q-ZAw9}A1+Aa7{y%L{`xUuddUz%
4~zeV2z7e$&*pbIjb17dZTw8@<*tTuhPW?g%Y3ocqgY*a#LSXy??<a!5m23EOy7wrsPWSBll2X*w0xryOt4s~>dXC|O^bjL7^F--
}pF2i^MQQ{1%&K!SaM^_z7#{)|Vn4>g<3O0icbA)uxXVW=KBR-)1C}d=Z{sKoy$mld!qM;c9FoQDv{lp0P(Nt<(%!rlUA9M1<Dw{
JckAU0yI~2oAb*ug+8bzMcz6TN5Xe<J3ZFy#S4ON40+E>U)T_H9Xf649F<gU7|JVM4IQSBj4jywb0!~lBTr-BPcjTzAEl1d6wX|H
=NKWEmL37z3>O<Ud8U(gw5)mYu2ogv9C3SVRkbrje1Nm0jxIx11u2xuK0Wj<+eWx%RKu%&Gt8d!BLvS|#u>Q>=#<QE3aQ8GcD!cm
x`B%(+|=V&!~TR#DXj7+hc=xYEOz12U|(~JPvL2Xzp!ES0LjHneEtUuWOVKXOAapN6}AKFihJ%%MDB2Q;a+G5a4c(q|^%RF^Z-vK
s2oP^b>Mz%xuzNTXfpUa_pyK)=e(eC|EnOu9f9eUk}jBgL47DKOFI}?%8Ue{&6{cUF&bOutg{bk}?=nMmfM0}>5!5UW^a!jF)4*&
gYCKN#(<;wmDX&pu2??EXKR^3<G9Pokxt1d<(#OSJ<j;lc+6XwW6KNlaaggKhZT@C0Q4Pbs^Y>`1mA!<om3Jw{$m|kGhi~!J58>A
)7gVgaim{Lo4@Ms}ijl}~ehc+!Te!DU!*tDOsSh3erj6URub7w3U-%T1VzNS7Y9(`)N_{pT*;*wi0#RL6rh}C<G#3Mf$hdg9Qhg7
Ue3Rz>*H?$+fKhwYL%6de)!s=!7m%bx%dl{RbF*Vy)KBkyDYmYq}I6|~H8j)H?BGOHtj>zyde)E4v+5TG*tD+wVx}p$iUO`U7{jQ
vsrqYy>!*$;pFJ*HlHneUEN@*OF6BqtellkXcpMj#ds{5ZRJKpBZd;3g0T{N($y-L}k_e&mj1glX^7Yt|Y>69vO>P9gw8V3M7qaf
2&NPcG(Q|lMS?ra{*%<H_1VcN&YYfX4vnxc~Rz+=4bCI7V9`=EKvH(D_?#Px+Rfi1+2KmSx2V3nNVYLfHadVIb=Z}~gTO^1+-f~1
{h+ovJYUgxudUpu^;^Dw)lD3^aXMY;IT<vH3%V>V-Yo0O1$1_2ZHT8?vM9>V*6e(;BRcE_`bkcRyR)Y{+$Vdd3}J&jl$rVEOTPi9
&DCp*mDeBf``VUw+A%pLYL?-cEx^~y88<otX4<PqT4m6@|q^QRfo!MCk1_8U_ZtQOjbV7;)hR;$dCOnapwQp6iDH@G`QiYzBO%|=
93Gk70tQHDbBK!dgS(rqEG5ijyfO)ElgGh0ozbjH<elAUMNqKQ`G%Dwdx^W!EK9nOUs>&ihn`U+WC>Gw`!k7dR;eAGi)@1J(bT|4
e6BAw}|app`iGLbnTzI%2II#FX@?y<!ADwm+nlka~De}=gpzd0x&IdG24+LVz?w$?elzN=hUf@9S=;Q?{vqo%U)<F6SHY-uMYmlC
deM$3*8r4i;CuR8PoeGU5ZXHxKwm4z=`2AXhMiJ6U!`MoQj1E;?)=6}*`4;uJ+_<fgUo8vb0T^+ot&CphlvQ5@^jI5qj=in4=ewG
!K<4}0O>b7RF&!I3qa-AnM_@;j$dm=chK7bE!SWvrD`3sq85n83^R0bv>RxBptsJw;TDIl3YIKf<jT%cJ%*kPlpmVou12b))NYII
I^MdS&xw*6IhDBG_N{i4aUZ;<>=a(g#mw)y(^&xa>(b(qes;(wSmzBZmLBPF#TCMX;NU;j1<HAi>Im)6e7xl}V|XeK*8^vQ^Tf|i
+#^^^F!XL(__eQS|tzelyMKd)p)^4GU92N0iFz)o{?a@1f_GR*z<p!>1|IultQZ=0&F>2&i{my5hS53k}hhQFY<!^5EaV$b@8!v9
bM8#((zXFOr3MMUed@tS$^MqYaRR?(qgJLD}-1B9Fa{a|t`Vn}9*HfY8eC9&gp+vFAPIlaBWQGKcQ6kd)z$0jmfg3AD5cJiDVdW@
$(+RnGpbQz#S6st)tXf}CAuEPHC`l+Ma&+25luBsJ`7N@1A<BMd5m(YLeS@vg8L|Pd?q1d@u5EN0kKrq&0w7*zK9WgjY?QTS4r;V
_&>N6Ro`t0Yj{E2Ll^9}z#LoeaRPGeXufi0W~HTSh^cm`=>WyS4A6AtieLu~tPh^lH8F+EJmdY>Y@I$m%B<-^*WnInK&lcue=^0x
04wig#-ri=@^N@6Pdf!wdXf%$2l7#>5eumUu1S{Jx20iC1(U!b-EWAH7=6e5V^pjqe<G?QhEnYX%{UBsghZ_-WspMD!_Bk&*(Dqm
x6hyecshGKTI0+UBNTiqDFyt9|)IZHyUAn&VhF_Rd3H1qZSlxI3B%xaqJTTV7db?zeTT6hNO1@jp;4q5H~%>|`gZLx)!U$V2YE#c
H|I`xld`K%Vy@T_2q;q)Op+`}{*tJ9*+jymX=Wm2R|QXTKLr$KA{)l%``6h~oO?N-v5&AsD&CJI-0>85L*p@#+X_8X>X$ArHduzc
m?Mtl8s&KzW!_Z_4cmZneC4P*=kYF(3V5BXCUz%E0*4904obqFlqlUZOqfrI1t8`2&8CZza5vIBVvk{S7WouXKHjm!aRL`X)GpGh
SdM~cV?WHs{<h`<R#qwFWtlQWS0$TmbmjKS{{*I0a=FA>b$P4px35a+JPX1_^^g2m%9cBnShCus+2_M=<4uC~7QrENzEE!V{BgTV
$~xz}8Vwq=T81i|f3N{)WLP?zX9RNr`H(2$?Yd>eG0`|@2G1S8+&QtQ<b=C={)dg~TVvwZme>=3hYdVM?tYhS~65hWWMb6(r8E8_
8j__IpS{urshV>s6B8yNy(iNUBh<19IX5yhzixw@|mu5Koa30})qi!daLEXKH?fm}?)VI(qLr_^2~Zx9yjTSPy_8R03!nLG(>(bG
UrG~&+4S8RdyHY*anPG$g)E}ijz47J9dvBdyKU$9z{D8_y?2p=QJMAso7P0mv7*#~@K+{ZA}9qQp|ep7YRvc7r71}Q}2A0pTa475
#%H=J1ix8Rqercd$9%5fQHOBYux)X#12Jt4L}al+@H%h>87vl3&!(Wv$4jl){1)B7IspWqO@E5=~z!u=M1>PLUH-SYFgVZ;-K>`%
$)0dc9rRH;QAWWeW3jR)WCbeR~P%(B6I8Sc_`k+apN?0zN;-ssM|oJU$eSq(aiSnvFmcn)01EvP5*2Uy{T>~tJgZN*rqBYP(^r=4
lFM(2(9LPqJX5zg2#a04|#^eS6k6f>9WE6D7~vZzNwJ63DP87wj=>^jI<T_t0N8g+f!YvN;mBhK8lW#~jrJsF|Tx2|SMot+&^%CA
Jafr#VZTRxky9mn?}CBh+7S>kdgPyAz~nfO`eWbu~eX5#vCC-Exl)8dCNlf|dEg@{XJx5WGZt`=`3n#GkGB*cDwtN7YNt@vu=kdU
meS3}-AYC}j#Y#RWD{o?LbuK~bcvv_c2_t(lF$*<o-?N%%iY1-t)oXefYZ>p--8TUI3zn6kKJGR#u74d${om!nE+k{Uq*-p#s)6d
FR_QNS`_V3%Rs`2K5%V*gh>F;B|Daavo@8Sa`N=E-xehf_YhBJV#Xl@of)aJ8n&<z07A7r|h<##Tznp5p!vviaJ0`KWw3+5>csD0
#7^pvKq`@s&;4IkM66zR6<M-G5-hN<W{qnUIZ99yr2aZcCKaUh;-LmH1MhsLw|$L~srXY*+q59HMmLGywaB_J>B4mSnlRrZ?ZrOb
lw3LIb^wB>yOz~}1*R}lx|NzU%R5lC*4=sN6b8apqgvM-oomt-*i&&c;b1{<o(w3Z#)(CF`T-RCvApPLtRU9(Uxc>kajkq)Wgg)e
TJ(|hu_aRWMl(TD?+>cxkP%vw)QWT<88D_|FIb7}^83CCU1L`7y}y;9MqqS*4oRpxeB?_OiG6pyJhN8e80_H%LoI7Ft2xT`x~ic>
5A=DR$?jKg4@nIs)&HcH32pBIV4IBV?aI1rC)FpWo<M&r5n-I#=UtkP*bkXMX7&Fj1;&8vmkU<7$371F!{HG7|T-`?j4*Xi&m^LY
2j?%VH}o2Xr{*ZH%LoBKt`&fAcZ&(rp)hL3nwdC#`$^@h$iNu+m>cS>-MY1_q9>AeSzt#kg;F1TdE2$(2#!G2U`oSz|ISx!nG^#_
ePHREJky)F;kM4nZxZxtXlq6nRmCBqDxLRHJE*K?Md9B<?hW-cyf(?Tw*78(HXO#7Snh5(?1wFiyreh$<f?ON(IGSu3h80rt>92C
-Vcp5s+N!x=e7)OoJaUdR(P8v_Cp2l;`5s^YX{cLDFkQXAQdBxk)yoA!!T*#|m3(ad-+GSG!QrpW}H{Sv9xl&;;w)?^E;kSYZ0q}
T_2QR~8zYkEKOrKlY{P*&^XyL_2_3vfXa~o#NPERk>Wug!6R`i}7T)^4w@S|SMo-b%=i@_2)Ps^SQd}@aD`fKr_u#FtfALrgD5K)
ISr+_Y?W;=5Nv9rAS)W5zdESM}N!bT9e-BJA?*U^j!>RfVLIROMye+LprfU^6-&`{#O2>{2K9kO(580Q8_$N8qG;{@^=wJ;7z&~Y
H10hTnL6g`dSw@q3x#3KYW9>{B%nCA7WmFAUXarGkPH4vwH{cg$^0U$Si9mIr>sPhOxO&Ihol|!iim%W(i*MDT8<@J^e%<1HOc5f
qh;HE^(Y>8FcmAyPF)-)LF<ay8B-Q$;Wn2eR60Fhd}YHL*n@OaLT(M#;hNQ#AwctzglMxzTnxvbyBN8LsJ9LDLceY$l0XYC>|O>I
Y>L=K`mfD<2495Vie&8N=rz42u_Jyka{LQjNu-<p;Qc2l^V7@4X^0vIQZLC4v|pyMR7s{xE7A?Y{}&oPq5W6GuR%vR4LAf9MI<AJ
>9X=z@6Nt)MD=CNYPtAj!F+S7i$Hvkzz&C`mR09=~Y-*~<|#Pi~aw?6=}WNpOidD9GRJC+)I5I>sCODq73cf|L&$&fB*eJV$ztuS
oYuXh<eVllNHIibBu_G3wPr*+GjTev5vgUvpINuCufL1!bEG@l&mfhih~&jlUi9)eGngDv_3k^uQg7$IU7v-}yw+5(eNNN-9<Ot6
*7)dBDn-NI<-ULOvSQ|q&pu?kN%hH;*ubet|g$3aO?0><gBq2oY2%b7HuB@7zRKm8^I;yI1ecp$G+?KH1OlIE3WP=-NXjxw58zmD
A*0L(C|ktnEoi8O7CrEfvjzuoHt-?QB8O-kN;-)S1$KS)2}fj41jF~I&WuaQKg8I)t_?voO6FV2t!>z-(ifrt8ESgy7PaPaFYD_*
8H64`=F_$uaYM&IUT#Bf`YZX59i$wnsYhjF9Gm--Ss82`jvfF9P}VYsozX_l$?8Wro9l%9&IjeT#*k0r=fz@l%}CBI_u^4cctHe(
oP7(vH*4d^(b+H*LJQ>3BeKs=){8jl*K@uU)aP>5%uj>ZFdef~l7k~h%2C_V_}g-B^$JLC=50q7N;o{CdGJuyj@J84DtZJn<@mjW
<heSE6_n#;zkN9?NBzCYkPY*tjj<BVAux4HWkU%;yk4#cExH6FXLeyK!YcBSKt?>d!RU^r;)>Q(yr*J-D#ugB^yxXV&mn_hlf(l>
qn9qO3S9|vSV{3dr5SckK9)v7-FZ{*CbcD4g^O%q?)Vr`*^w_Nr``m0N+IvT{Bjl_4~y3NG7)cTC>N|bReV4R;Q9p@-X$0@)90gO
|rrQ<+6i?e7vrUo>g8Ikufh)27Z#shh6v!!{x&ZK#5Iz11Cydrneyo|j>_k)ppEOC~piFiiUT=9e0IPs9|HDZ<efOzk=1LEweL*h
r*&x!{zyTpY9UWzY`bO>3OViKZQ^k0ZaJ`xJRyx+xC%Uf9sfMxp~>bL2(01UXi{9^Y5aUM5@&-Ui~dvO8<TSd)$JGUi10+pVVa_Q
@@`1HcWRcR^~DM@(Y)RpSHP4%WM@?(YJGaGArEk7xQxGaA+JUs+a41MI)p%Z?MtN3d6!OY9=n~ap?dOUIO-<0Mu{iU(in^-MG1?h
-HyIKD$Q{1)D^RCHi^`f$I?bmz@Z#ChQk?$gpx}-h@O%2SNr1fsQ#TAW@e<%KRS23ebU;dSKmMELHJoD`A_|MDg!uyhvb2U|>kBf
Y2NXc!h_FahdQ{&UKPy3$We+eQb@02DEsI^-A&+~41<bYmR&R?=fgZ%!e0tLI9AivYu0u@6A`8^Xue$=L9=7}W$WWNN!<nMZFvq?
}J%$Rp|Txwf&cJtRl@zp1LS3b^*E?@F;u6y;Hy{$3oUCsw6jvv2w{N#V*KbonlZSGVitM=CxBDNz%Z}qkZHn%^O2mfpt<o)T1x-g
M(hk40lf}D-S%M#iT{|@qV77nO7sv1_ubr|p{KtBw*Oy1G2tk2+%2a1x-js8K1{uMT}d{i~td;iO<W#4%#m<<t#bo!v<{O68Owb%
QcpL}NxyY=jPsmsZ$xq`_zs=gu8Gm3K|3(kjDuDo8^o6V6hhOsA1Ido_JW3C3~uiPNjcNYid&r$Zwrmhm^51k3~=aCNijr58xKOF
=4Z5GC;x0OPEVFMsP08Yp=J_3OHQtcO`FUtY2@ObP<0QwEQ|Eb`^RjmW~t~qbM1#lZ;Y(CX}<=F7ol(upwwT8K)@4Xu*@+N8S5&q
g_T#A=+7MH&vY*bebzcaL5miiq(EjWI98@4eXg7-4Gugc)B#1iyJ@I(`?_DIVfbylHYWeM_}bsu!K&f{K2$6;;;4cVI&1|54#WAg
?&pZ%V~;&!lvo&F~C5$RrY8%ycqgi_BUMbrYfkm-Zf25-{|Sf9oW;n(L5us;9%`X)o9us(l^V10Itg!wb#CaX4D!~8W5)!S~^1M}
D46y~o_7~~hgI&Z#*g#1FSzH(~ikl!sK<OhJQ?*Hie4zMP+ZtXppG!h8CcaSa!sDKhg5U?R&7klqmP><cjUJ(oS-o=Ips8~>nN>h
{~2-2i?LLfae|Ln|{dp+NC|MNUKYM8zDyViQwyVsr>X3iTBt+x&Uca@_Fkw_&z?;I-$dHvH@RJIzi25-f_$_G>h=8V_l-BblqLT%
F+i_mGJE~KdpuT&nU9K#L+0j7ie#En@xRC`1l70@DN=LO$drb^9~3dvFBAZm;3h5R^UllE?W2)c?|fv5I<>Ur7}C0f}NMnx4H3?g
W0%x|?5qc7hyrX*KZ*X7G}T;%V2X|Vn<K{m3N2J0_}z0GY#H>|(MI<Wqj&XAvryJrfe806=sAtStNx*$K_nnHe-7{UBaM~2GgQDF
Yg+q}h^m@t2IHq7674EmQxc|fHi&_6x70&$l^|70@g9{{;{oEQKJ5tTaRA_cw$9RO{OG-4U@8#vy!4X5LmC|mIeYy%REL?B7P1!+
Kf7z<Gge7I<TyDw&iG$V6ClJYEdDuoWV(YI235iQ)8Q7%vKz15Z_Nv7Y`xGQ#6+(*4BX6&<U3x*5ZSaUZ1g5oQUEHR=$eJMA+>gr
+$_2pQ_0j`Y^)Rzh-)R%k|*56EYLkm{~>+g`!&=EKa>o3Uy)?b?#^0Su`psebL{5++IP{dLoKV$VFKivS#-#^G<ppC%%wGHS{t1+
0r7c`i^BLMn$6hvUBFzDZ8+y$}3pnr`3`Uj%|pMTCKK9jLn;{V5p<wl<=B;qw+{JVWNmWa%u7b<fV5qJWQDY6i2#2(kf?KQfP*#g
r}A^4>wG%sNulj%}Y=#{J`iYfHfI$G?-TEmR5VO~FndO`g><8xtg%1Ef62>()}RXfyAgb(%8`wY|<leY-}_9v(>5wyFm%kM#bS#=
cZ%Qq`nf79^(t}7x~f4}-$iw?11{iO|t_4kwx`MH%ch-ylM{EX|}jsH+Ueuis9e&!)Ce|PaDqGg5oJ0jgm$-`j&T&OUA_YvsdFiN
iC1%UpI!mN>M0R7X)pnm|g;irh!ZK@1_>68?LHN^t}*q{l-wxwJ!(0=6GdYQ*76N9}?3pu+ukpszP-;Yx*5Wc(4C9&b~W2bQ*Tpu
ESoY5Tl8LkgKbrdru4XzJw^5Od6A%Oac^Ue>f$b$NLYEHeQR1Ebq@h;TQ@lvQS+J(Byah^(FA|tBH9HG8s--7z`Tm#mh65U|%LI&
$E?f&JPZAw^wJ~UW=qZp8%bD7SH*$T+dn0^aJc|YW5gc9;o3y1l07ax=LC}IAtp;PGRdtm+wTVejTc|reLJN7o+6hQwXUB4e!G(i
7WFrk0MTHX#@%FrUBZAs%0P3Ejq08n?{(F6c(M)(HD%&+-pAt(HeH=tYzZooZSGlcu2RD&CG%!3;rYsVeYbC|ni2cJ8qjL#jtc^}
t&<Ol9AoDopOHV)ul(+apWq>IZwZ5p68HX&fs!r}lZ|1GTmoFHg=_=Sn@X4ND2`%yijZ(<5RMiRS|*$97Fia6KxaJ%=m2aD=GKkS
UDm1*_Vrxw=j@4rBK+vhN#XP@@yQ$SVx<fLm}#W~>^&Kqm>F*v6)=d3T+uz@!6!&eK#D5{aQ%V%c%u&-!i`_({To3~K=lD$vig?n
?m%A4zz0j9oB`8A`w{E#g+AHB~vK2?Z<+m6GRVHGg|xI*mLwDH)%BGrCvr1g9*0PT&x;S0;05*_pJ1cF+hh1x5A`xLI4P1?(D&YJ
@5<zmp@YID-wH7^hUa17y(wHp1N#MfaV{{-<pmqUD#4J1Bs?$2%Q-bZFFs{cNk^w)agFl*><s222h;&jsA{0RVDdkTPN0kK~)pHi
%+x?Z1UH<8%aP3&GD4!{TIvQr5;dC5g_H5^%In9dhtgul{Yx%^Pw-SQXuhJQ+$Qe~lb!&1_l>@V%eETo5TAM<0mv|5Sq6{a~$FF$
@YoEbhTG~e>Pbgs8`Il{mGxVF9h(QN#Lp9dqg^8)%q?oa3Tm+0L`2bGQ-EY&fzqYi$o)uMU9+R*dmZ9y{tm-`7pYKEouOdJTG0}m
)3y{1GLEFK`r@PUh`+5V*2_~tJjjBx!6=nyJtZ?@vM8?@I^4egl<NqdF#)I(!_T&7nmaUO|pe7+<F;#*CJ_;4PHFE80EwuVF357Q
aZO8UFQdag6{*WC>ITNqCI``{G$^aLFu$H4in`E&TfaBw|W&H|uDFppS<O%H8;i{~#kIX9WHETu>;f4kL-rdPo3)C`-JU>`Jy)y#
S+oT$8V3E_8^Ud!?EnkV}5ExmrS(I<JUb|7V(xz%rPr`|FB)i`e#Mzin~Fp+!Shu$^xa-=o%RRT9=lp+cpC9h@9z%w}%&GW5+tV7
7lUVY9oQ!3+it`o6e2q7fOil_$;mMR~rx&z_4#GJ_QHiRn#;0bg7Kw42lZy&veeu3l0e2$X#9)Umsw3j&m?R5!Adp=%wG`@TrYc<
)(pGxBUWB;uJ;zRfl-**m)Z?VamXN+Z&JmvDxBc#9m=}*=`f6WG<zsr`B{{FEeDuBps0@2h}8b0db8>yZfZnQ%6B7`JDa39|1TBN
;5u%)*tENc}<C!EuynA{oFN_+CBPOJ0NxQdq{>@1GMJ<PH>!A<bALGIlhqqUooCz+rTfUNDEMia@;qWM1#R;^|a*A-A+Qx()V^m_
&V)C0-|$RJ7pbrv?AGDtZLc|mIew&I`CeryJHh$vbkhPk?1`6rQR5lo0GO`yU%6+YqQ6MqEaVq$5u2R;&lf8c3valJov7i9tRTNy
xoh>-RoWac=ur-?v&4@9KB2KhJL7_I%vJjqKDiH}8%Q9yj>`ysw@auQ#Ht;|SaX^S46utrGwJI&Ij5BfXdE%bK|Li(HA0Kk1Bzn6
%uLv7>uj&4hcui>ZV7yy2MJ75jKRfW&cQRkm1U4MmwcAd0-clu@Vd#psR%?w7F?=CP`)9nm=P2VexXnzchpRL1;<U8?SAXwP|Y$;
N?3}3B?mW&joVmp+(L8Zu?y$-GJJy^LKX$KT=9(Tcg@eU+j=}g(8+)R0<h*zY8r^rY7Q`Splc)y_0nP{&T!>6DUJnX=o6dP6h`-y
T2@$YqLogBXEkS5vKxEe9SDPT2l!SeuV?>Oaz651P!Lwi#PNPFwBcIr;t2@h6U;v~NF=mQ4CcZdS<HT9GDo+y7hh61CWwEhw)>90
VXp@9CLmqLHXP)L9IwS+zsThOx+#Hu05UYwx1k#&jc{H$wlG!ef$diWHBI7D-e*$Mfr-iGF%2B`d9i?KMeuhzS$rO|>Tk{XS&|4M
D^J#88IG7kShzlfbw{FFO^=~w~gLbOVzm=sN>PEbx(KF2z=w)DR4ZLD2~Kc;NJAAzIz415m$4_J>=sL2G&deAetP`L}+Oyi52g~w
XpYallgi1Y})ZNaAkZ`D0Bmngr8?~U;LL=?Sb+oV=a>+tEy4TP<ugiX>OCXd9Sy>$TEJ0T<O#o<BHi&!lBQ~nDl@%f=G2*mf20`V
F4k@yhJb4@4Y3$z=WT{}pBleKKWLVx=-pua=qq`zLhg!WYsOMDjq*+n1n$@57sKBSlvTags_ubA*H2GjS-tBjhi;3+TMdp8C>kfW
6?*1vS&RRo`B`3(}qpVp{?{9#_h5Wa=RJ^jVf)dM&(9AF@y=71fMm5b*XYj-@S4q<%OTV_<<*oWDa&p~Q10j^Eoh1?bMa98?6+!w
uoMKiOJR3u3ege7a<5{&M8(sqD|*BXLz5k&lg!3(O7>ilgv^EdJDWs1+lPxc5adzZA%LF^C#E|Bg*<}yipd5TpCv=@#+dyzuYo`u
Go&c)L6EF3AoNqpOAE=-6oN)GW|X(RE;tJ=-3;FBh~_r_<C{yKHTt3f``d@P{9&xeuz7D|am={LEJ)p9}jnySZnrE#YF0Wge#5&w
z|8FMb{$~s4!7i|63=zMhzkRnTWuM9`{PfCnyb(P)n`Px>`LT=&?r!qcXN$Tr={#@3qJ6B8A?Wv8?x94hXINtl<?w>2m9V)D@F{_
^4X)tujI})$FD%8QNwWBl|JD)38(t8HNkaJzNnmhXz(!aDODXv?_<M+|TFJ?rX#t|{ACgQjmvsTPi-KF$P_c+neMf6=DR%RdBuD<
W3@yex|I=Fprl!k>qY3~iTMi1J%DTVeH{~_%q^=U>vmzj0X)uQW?_{8yBv?0FBl@Oo9WD?&xM}!}29olxj+72iE#d*^PLx1(C(BF
3pNPi7qSbg>fo0|NUu}%K3`KA7O6ScXy#79^$i<=ei!L@tft@@<e8gmct+`^smY@zDoP`igaiCV*bsL{bK*o&(^-ER*COqlg3U^@
!_zyIAgBo}=6e}fmi<;m7-Z4kb0mxlw<>&_l0s8Wp$eq{c2Mc;bHp5%Me9vECZZ1gm?p~lx~M6tLy1Ew0`XL|apQhk5yVb|A-TpG
8o8u*89X;AU%tkaO1z!^b-x1`-0Yys$%A^bzC2Q`oX<XD{+iSS!{S}emERuKq4%@}@PB_xqOqWz6ix%I4Fl<Gw@*`sp~I}Ne>_$V
Xr7DM+`4YY~#cGSS1y&73*N7^*~lPZBWV;k&pe|;_%djvr*5q@CNC)IlsX20HEM&e{2mHmM@dCMc~5^52Ck6v*l^!+u*L3MI6V|t
S}>HD0=(H+ot-tx6Jk##uF!=XoySkUh|D8>okk>+1BrmyHbE!mU&z+lc}cqDwH+;M_#Cc3AF!TGfZe<B*akAJ?Lthbm$CzcTG)@G
}8`|FDz#W@!n(x2GHj(s`y&MOOw`;qKvrU<{G)N0&6t4)#<zNUuZyoT~&^!w*s@@}<Oybjm9+Ixk14Y@2`TXuW4G-<Y-SP$fKdJ6
Tg<nO83N@Wfib8(6ppYd3-qGv3NOT?1s;S{y1x4??PB5eL(ru8z#2<2k-R`#T4E_qkN<R;;IPh=InOR&q*<CAShGNSHR>pLGQC2c
-8U#1Uj#yM}EX3}XF``~E1Y<vU7-8yK!1m{`05zUQ|#QFPX>@A2BdJeg9YFKMG{L{Z#doTc_E$b~tY$ScRN?&js`X1ZhG{P>|gGo
d*2ujB%%}muB0uQ^+e*Jn;x%t*rbW8S8n4>u7R{hP>YT}G&501XFz>3#P>Iwcelup(}_$J9~y;H+Z&i{QA&Q5EN417)4Xwx4VFp6
j>Y+n|XsvcTyFB8E`ys3|@Y%{8I=zF@6uA^9}Y^I8^*|douQmIeTL+9gM#W0$jo*|sZy34j~L^zyIL9r2Hh}9u4QKoV?k<-J<gSe
YYewSdcDHhCqU=6cJ_Q@c#JECMG{U`-To2jo*RFQ^9Dqr9)(AyvfT_pa3kv1dr!c3t}TJvj={E^r~1sHc`5l!}RH`|wxr!vv?-z3
g9qhtq&GtQa*#G}0?ZtR`(@#7n?;wQ~VvJt+e+dr%Sydr&XAhsjWcc&pUg6uwK&fj3m&?S~L+Kw8s!X2w$jZBNgd96L+4AVcbI$Z
K-Emy))yPUP3$gUyF={6&`JYz)7w%g{W@672L)_EoWO6PNPnD>ozL~)d2CRd`b(1{?K@&b(jw*gl%0$C)^5Iz~W%YM@wp$9#hjw@
vXVj=nfCQ*J7e~v=nF9p8Af*Fq3aw1--tX*9}?9$Gt>N0c`l81RHo`PA#5t&3|@LY8{$rqoBl!58Eh$&Yr)C}kgt(=YvaFpQiBuW
qtpW+;bk0Oo?LmaUT328HkeLxS|+(=)j>_yGwvuP|O4Ns<YEA%Pz@f=i6FO-ou5l(|S#Oab(@p^%AYS$I&Qtc(!a{ByxYs;ib_p3
p!Mi=S(R_Z=m=sT%P4w|GA&5-?Dmtv~_SC^)kO=s{KmvnMuV~Je)QEPieD*e2Hh`{{8lDcJz>-{5?u;Ppm8_W=!pxBQviKS>e#SK
&a)&Ur&T!L9J_uy-o{vACs$fYvW7a4^VqYrUnUkd{9=SaM&>3oX$;$`455HW8G<q8<3`ON>n&PNli=>pZyCreM4m7#f97FLYT0#k
8lGYZ@IpSSAe0n+9|O&SVq8X<K^2Qopi8<S8V&NAenYWCNZYY2(+lYuS`;+$gkSi+ZF(&5t52cYk^+ANiRF2Yzi>HA{#7Yg*<X~?
6Dn!wEYr)s3#ke`Qa$yW<h+KvB2@-tP^VoCDTdF-v$)UIXntGzHsw`V7~s&eEf)+2LtRKBN%<mXL_j>1fSUnas}-u2KfCCocbI*d
l<9T!+OlKj*LN+O3T$`1f?=?%!jAeSnUU<S#h5B<BkNPcEvzKDlnD*h0M{ER2!L|zVlijn-
Jp*MvjKT#U|)wLizMF}~dg@xge^BIy#gtU1;??XSyPaNH<G?Sx>@d{W+5sDW$tfMd34JL^*%=ASU$xpe-vh>uh3Sv_QYqRdt@yW0
@kCb+mlfEz0k7|Uz$2R=>T;uD(MEJ!SP~-fCfvPv9Y%jY%mefz#pMif!{gh2DHmr$DpF8#?)R1YW+qh6ej-9g_M{0<rGtMLRa~vK
SNNi`a+Vr6=6_nPFhq^@9SZq(~l5tyPC8?iVm58F5I$ohfq1Hu!2nE!-8_W?1sdX>9-ZYc?*+H=WB`Tr7$I2g8?gVA3dcTH@Q<D0
rOY`p_^|KefNol6Ckoz*I$z95B1=Qq18BI#sY%s?Kq<$uU97n|3xbt%s)cM-+!`)yEuK%WMkT{bajN3^4H0eC?xF)V$7X1%gJ5Dp
KgW%ecB*b~7@3FTAEr7oBmM7FETjRXqO5HBFzE`2IRj&kV@(zAPuJ6$u_ok8S`xXSwvZ2647jpQMsh|X|an=oAPLgZfpRik-$@Tr
j<5qpU*yw+ZXmH)E&p6G1>n6^dtVyn$gBF~ePp<FF(rGQ>dedmm+Hfu2@~rL?T#LKPx4DsPaa7}#&i}0MlIe^UJ?R5EGPu5rP+Qg
SPqOeE2)Vw0p<M4L*Y^d+&SS&%mTE7P!=53*b^blrGiY=HKhowt+oN)FefMaWO|^?nAD=!K_95H2PnuyL^5@mDb0kiJFV5upj`Ow
<`D^XoPyk~fDDiKGz0HV?)(xcZ3y%K@gT8BWcj|G!=A`)>`oHnNbo{Y@%d-xD-Q@<{faj;U>ly>O&Cw^hEyTxr2O2Q*{)_;LHYr-
u><NK=N&fw3qU-*2EkAf(3OKi!*Uazi;kDsITB3^({wcYZ>OP+{(SsQyJaOJ>yzkK0uDdrsf0Z<nt?k6aIM3SP7*2rizAXrL+B;v
>+F=NPcCf3eSaOTEnf>?i{}4oi$N#te^?<V-+W&7n#^8qu#FMU-D<QvcvYp?l%OBEW4B+?h;pE<N030_0U~E1?R;(VID#$#X(sRP
|;nxw{Ha9Om4|<+@rPOy{oHOF_$9@Nd|GX0Cy>r~2vCnhKbLY3zHwA-d+GvZJswTO4`*6xqN94eqv`}!Xv(FbEA4PoB$0xqs5eAQ
k_Gfv2Ijpw7@z3}b&_2ZTE%tx$)MK^?#B)k6q?7)ZN=A4h{Jul$0rWSeXLHfRuh7o*RiJ0;w^tW8{(*MJdl60eLSk?H8Gubh$-GM
scrz(>wEdcfmMK4;fK9dRxixb>Y`xb1TArI>kR6co?v?6Y5|4u123soj9C}k_3u@|5M!@5TOa*c3<7cNI@rB1j`#LxN*M7j8kT7T
;;+f?Q<3{4?zBtJW;`#iQX-?)bZ5z(3??Cwf0GP*q2b}l362|9n&_2&=k%!U~-@^E;X)t|C;3Vd~Ydhz|(Z$<xXQ#t?dppU^(ZO2
)JpKWI*W0AGH%kly7=tTSuZVh++uhzeAbNBs&l}9Sw=V=94`o1oeA3&Z5O_SaPx!S-ZC{?NITqT7c%mF&en~vkHx(fePp}j37RgV
XH#_*Jr<$MIVu>c1_X6coM||g7d`=q7d(OM@d1O4xN-P!ow%6iss$e`BgB|-xoO*_>1FY%a@H=@BC%N1b7~#2t67@s-M{)oAcyBP
z2Oj_5_H9AfAZY);@q~hV6Cj@djz7*jhO6WMx4()|=l_ZS-|?aO_P<ug|L=HC4)OXw<3G>m8?KK3-}x#EnfyQT|2w}&eD8;;<Nr4
wc7)AT#s9zg&)I$&SM&dGzUi$<saNy=Z+>QnzDrm0|8G9u58L*C@;_`)Ew1MO-}Rz7mi9mV|GU0I!m>lv{QtWi$FGRDgn0g2e}0&
>;cET)yWXvl+W*m?zx5&B^40(7&)<47GvrYE|D`|oCcMSf`t!G5RfH%))%x?dzD=^y`yc)JTMum!YnA@63WL}B=P-4-&lm>WuSW-
Q9X6cfw#Gl>F5iEYn`B$crN3MoAb8ynaDv$11lW}k$r?WhfCO~oA<@BowgBw&;rkQvN^AfR7$baU+#`a%5nVsJNP5gEqklMfYFQx
wkrQ$V@wd~2-@7w=Pt*{d&P|ik#CP3dBK=RY(fYiH^#CLrekGuq)&k&ClGW<fmFW%N5?4o%kWmG|EhOym*^*~N0XWU<BzD-Y1Rg_
?d3^W{ap}oFEXzCKC{|*9`y<|GzfbGZH}SPUbI`jvx0)7F<8Mx$JS~36EqMDe!au<nR3~K4sBZEulr6d7YWcz4bl~i~)lI#Dt#@J
)9}Z5sw8_d(Rsj|})JnSDI=-Z2gjofBS|*()p2(yku6hQDc43NG1`4qL&Kl9iKF{75c7OX9={3{S1xFg3IbZQW4b#ePir4xj!rc<
ri^pF?R!vj16<O(fwK<z2{LjU2A5DH@btBv%0fQ$qDc(1)AKAqMLm%SNb0&Tc+xB?Q_tYsLi}n1rdQQ3`zf@_K_iKLhHioY5m>>D
oxubU8((61&k1Fdaa#H3GLcX4Cb>rrwZO|>H^qDy-e)f*Ddy$jN{%-f8ajOt-`=ChHY_xl;F)mkWR*gNRpOqw9<z>cciu;!7$dWR
Jf)C-}e++)BWo$j&ZdR*b>y@M5Zq+hkFTDQw@lu{cv8BW+u}$*6c9iv)l;a!pHp({)3#FlwXVt!`MgbPX<4%o#eOdEBqxaKoJ?}+
J3dRY?_&ka$ufG7=>el6!$Y#-)e=5Yo9SyEIut!=iciZ1xF202>{kGGl+(DT+eqb;A2|E}u)W0fO^>e_g!qC0(f$^4>c6>jx9{<&
Lxzw%10@zj!HHR+}`mh#&3W6KUa~3+e91#$l{Pb&pptOBD(U*FeO?z;_hhXCaNf*HjdKLgHhKB@CJ=98cOOCQAqI3J+LUc<g)f?f
n2=-XkZ4d!qBmh99xMImYwUXfT5@i;_-LD^sB}j}q<)_{r4)3HgA~-s~jo6v$KC_+qV}lI<8x7&3!E*>1q!pjg>;3#=aA+Tl-$P@
+)@A>w<2QOaj32W;v5gt5j$b?##!tz3R-HFd9lzy57{4Pr??u;!spGc_hw*c#&7w&x)$#jW2jl0$yoFx%Qpb<i598O-c~x@3MIFE
6CNO^1;8)vnH!^;aRZmdJzak@NQ=F&fUuq@fAHt`2FI=SN-@R1Gzk5Scr;K)2^Utvf^6!X5SNFY#ntyAgkbl1@`Gat8HU9=HA^%*
p$Js^rtNDi*LH=1(ztwo{tLER#ddNQwtz|m&D3X8T(pXDazgv+K>-mA|`dwlP>vw_KBI?Ek>iUIvPcVL43z?7X)b$%w4D0v2S#O}
pTy_2C(qR4CGP>Oi{nYjQgbC~SXO{sY7^<#cI}KRBXZ!oxN6^*vI~2hBJ%Ya0ch@BAmu+xOgPU##xWPH2xNbf1Txr8fF57<|7yR7
IoqV8#yDw%!0OkC-fW#6-0K%wjZu_Eo$JQ@`aLsFo4I}SdZ{_7zVXD>C+zx=D0VCYcKYV$K=zgD;sJ<1cwv@MP=hoVuu>cz)GF2V
&aza|0dnykuYsk#|F1dzH)rH?KB{pL3IJ8=+u!}K`)6w=uwTg;~9{CX`M&{eTS8FeA{6L1P$KVkJKgEpf>dpGtu%_1Cm8${29YoO
Fv^=_H<wf13DMlkW3oS-F2b!Wf2tU7=X1V-SdE(G6Vtsk>z~|e@CG|t=EraLpoKcl_>-YUXh3UEoKgKBkrTxt<PKFe7&E(S)nLj9
R@77r%wGP)d_22z9J^=+Q3X*_{EKqw5u#kkvx-_o?X3H?#N6U;F%y~??#w=l9Wg!x!oG$uDvCS+W$&m+j(>awQGe&8<8R{$9UHMK
l5zmo7XHKNAYs=RClWtP)(l+MCt<2k&LBysp5nIgBE#01Qa$sZFPzgWjo2mQr$xmd`$+51KFHEx!I8SfL$Mcb0H_Z)3SQ7h>r>}E
sb6ajy9kjQ*8Kr+#dAjYqrmS19!V#awoR(>5^ZbLO;4!*c+D9wxv=c;jtW)f6V;Y(X3$b*@Zop&Y>u%NDBcTd9r3&=A*=4yU5-2!
G<*}}_jr$Lyjp996ikW+F{nKTdVHzDd_R(Wg*GVT=^nBX!+q_?L$=&*}<z?;gLgkqU(xE!{ht4|oSt=iW$tBT_X|UNcsLZN$v(-A
k(}x>q+qf4s-xwv-_{|NpZIfNE>a$*R;gZ2VXKB|)M1d^Ti#4ZFz}LM7c@Ku_F8AK1IE26Ly)rliPol?l{Nnh01L!SAj&wYG10$c
7DUyqwXwK|hS&%YBl#M;o_>De6^eCUu%l*bk4)aOhDq5fB_O9|~KfA=nO%^`Ss>FXvojox8hw9{0tP+65l8HSFM<V=<{g<#usuOU
mWdKO@IGkW#<NZOxL!VrW$tPC;aLG8Z?v&|<<G*UcsdlQj(4Qa{@XN}r-+ef1E^aq{(#*7j-!>BaO-IUt&bO@PAD7eOHJenYC$xz
6pcoV?o@rOK?w~1T$5q!X9}uiQLUrnr($@*^U{AHS8mLaQ5n{bXV|%(4d(%fUzT5vS?+q_RWBwiAnbnex&6Xcr{~h13wzal?b3fM
nJHGK44O^;rvhm;X-2p<iuMB<%{vF>}{ih`Pv_Or2$9INkkm3o_t^9X<59_&@`q|AiSI3v+?@Z*nK)3Ypnt$_`PEU$+rHl~&o4*Y
R&U^aW&*tC!T`i>R>Qz*NfAg0k8?0|9NH+L4fA>m!y0>cXWBi-HJLP)^uCv?N|K{%-k)gkRboxX!e@T7#Sf1I8>fpS;_2KP{=sfR
FOX|N`{aYV!-r2VNm(>gYtq(T!xQ)ZLIQGBw;T+z`2$AUv|E&*8#P0o9Svce0`XCcHYM3zw8~$4#(xhjMvURP()cT+`=T3pYah2G
gz3&kB)m#^@fZ@tLs%^^MeC7`K3NL}%I3}O#jh1r<{~Qxwaq?oovD>Usstc(S*cwB6ZD@Q>$S-?L>Z#;gmr;`3-l|)$>gJ7L0+2G
s;rZhWPl=u&lMwnns`I^D*>^?}J@0GHOQ|_Egy^~x)>2ern=7*<x`in}vI|$zo)gw0i4RkCL()7AD$(F~h_Id|7S+VeQ4|1%tE{o
;bBSePd;hjpks+gp=(`DPqX*zmhKo}b#LtC>8GfBI0>Nt<0D|AD>o|#C1nLqw!e5k;UTrvdrWD~Hvt5w?r6jb^q{$}%=iMzhax2h
8sOwp(wMSSXNHU7Vc^u<=xyqRRowW%8tSyFm%wZa9TBfd|_uZ_=c|JEry{X9#_z(f;qH{{7R-kC5vA&{ApkZP>SXer}^|1bIY6I>
9R^lg_Zn6?ZCpKMj+oVQ#U2bb*NZF3JAnmfVg5v|7cnTOS>(&Vn4^zCd=~B!y+AoiwO>WyRU#V$;50R|y%IIJ6qXVxg`C->1Ud2f
1O}iA0&Ca{@B`NiwX2JP2Md7Ike~Z3_PTy;G`Ob{FRj9N1*(Lv64@564Yw7$nNT!=uKXru$&RhF!0X-{jXXw<Co8ppWQkNnItMRP
;rVXD4>}Y$&wPjUaWTK0*adb=nS=kS|X>S5cyQxUu#2RDS7I?_-;2S|6h*H|gmGXE|ti)Y9N@-?*cb{Usv_7i{0Ab*yC`eExc@8q
=u99%WE8<Xkh5an1fV~X;Gq9%m9_uAyZ5-d#X1Ax)T4rlM*!3maq<B6R_ANtu6&7bY5xy-}*qT!CG9uh-wqmr~G&{<Tl9JvsmRa}
neu>A}_`MsacEmJ;N|D~ZNgd;~d#lSz=KenaBh=OURD*1?qS`Q~_Yl%uo<U!z5!fU)j5=RQ9i8$xH>^un9*fV``S!7EU?n}UU5g!
=epIoq!UNeS#*~{C2Prkx7}hGE)VIYTtmlYU0KJqFL(>JdLVHXibi-ogv*mJKz9@|$Gep>h5)=AM`eC_1(8}7YNRrL&TVLWW<xnS
Q>h^?)9?=}oz}zGKW39Kfp1tdGr&Pl~U6=&GKr2xNs`_bQCQ1P~Smfh_@Nt5<rbN5(<eKVNP#j`^0^pSM*fRa(RH9p-ONhR`>gLN
)%uHh2ZFYX8a>iYFA*h(>&Tm_*UPavVy99uz&#mQlxoe4U2NV4FR=uS7Hd0UY^zcH{j{XBgyF*L^VpOMDj>?)b0NOgHu_n_?;XBT
Vnmep&w9XjZB@k(6Q81?tKGEry>HwgxdfwSopGU-w^w_y@&f#Y-BT~Q3R(vd-W``|w9}M%O7pcyV;hAROsG)Z+#o%=>%+FnWb$*i
2YQwYIhY>yJU@6RxM!PycZ}fEKC&6qT??8PP%#W~Nou55SOnCx5NU^h{ATU42JJk6(E7JwGn)Vn|vkZaxp>?bCGmK$EpCCOf*XEc
E!2I0TQs<{fCqy(u=747UZezpz#LOY{6P}9mw&*wZ^t~Q%J{Sb+r)jOaehfwqlJ(4}pL$7z@L~OoidEMS<7W{=WPa8@F5aI7>&G}
iT|dX!XJtdAroC$i1ZJ>)C<E&H@x`N*HB_a1qsB=Fte@r%b^T=HVIWo`NZ`PT!eRZSwyWz$yMGyK#adH6XJ7&b>&LiST|W~PO^T=
|u<QS-4eJNzk@b^a-BB`Ait~=y-Won)Fx0pFHEMm+>h>%Z?iE&ON3}nP`ZmW`t#8NM^_YdCH7!ri%e0`r<u6q0n@r=JQqmVFy4c!
<LVas1QR|x}Z~+&=NoE<%9fkTfzeTNYhd~QsL^~_k!ZH9*-}HLa`gW&nzx;)4a@%3*MIqF;^LlE18&cgPz932Iow)n~0`+b3L{i^
4#SdTjyOk;Yg9E5slWtuuZDJI6Ce@kicHW;`rLmgZMor<~HG9h)oum`MsvHrpK<`X|?5D2kUE*&h05HalJipijYXAgPBpfw33;%X
S4}e;tU=qLJye8F)_%J7gKSlN0P*-BP5E5HlW|wtcuIkA-UK6{oPwZ6P%PS-A5WHwLfSRc;$Bi}~*RWo7iFPGX<n8~tJX@mb(ojx
TA7=IUxRv#6#ea`e&nMBVxBl<>)HrAQA^g8_!V^h3K?wik?LXG)KJyLt^I5@{v+)SJFKAJ1`G^H{gm02*`%phq-V?Au^Oxn5B`F&
__RF=a8ccGS`_118*52o7Z!tb^w0}fM`UPbW5{=zQCL(X~CCE&}rP8BF9KE{LigQTZWm8P}L%|K?YjG{rWmONthbcW;nm6!Qwn4}
PL_IFC{VM$^vPr5Qx3Ob4RXtw_Cn1`reY{mYAA;`5P~&VJRXbBZlcuA_=}Bbb>x-A0ah{V(gkBP&SU4;EV3}vpk)fV*@o4%|@r$n
$SJG!x|4hz=7lY0egjue*)6qM#b?;DD2TPM=$CQHR+fjh+yxWEu9x~8`nu2+hA*h6UO_8K%ldO?uQ#v^QEp1xn^d0uki5A00aS}g
HAE|0+Jc<6=pvPKML-VSgDY&Clk27YRqi0hL1?q7fy@|%^`6dlBn->KJ%GL7?^}GwzIAw|UF3Fj2!6R{A91e39822-%sUFVP-VVU
skrx@!6A^x(65;!_>b|$^y8U6#VE13nqBAXDh8>+&=sNH2eK0)H$1}b)h~{4Vp!GzWpY}}64AYG<6|@c2PO==?sDWh?FKLW2P5cf
m$9J&>qER*nSye1^!oLla%aYOb<Enek_QH2%cj>WKYArKyl5uJ3aTA##igNrwzk1w#P%uM1U$pV&34Yp%LiK!sN}?6|56*ohC63O
bbtY<@Do#EIz@mYyhkVt-6zDZR(EI@WTg54&K~&wTclXOa)ni6)Zkk~ec~f;i;UHqy4wpXngdZU^lHHH#%>}9*dNTkn#4apdcU0e
A)z9wxI&o4|yDA@|y?pbZo6Y)EEhbIxi8hb@_qeg$Sz7-+PCZ{%@mi1no==Sv;m`H^8|TV=cvNQW&meOvb^hjlBJ-C?fpO^xw(Oc
en#|uilMw}ETxR1io*RvWXeBme{t|`3&15`((O@2~FubH^DP;Z*^lNL7d1z9?{4HmUrf*TI^LI#(%-=5>%sV-b%-=4ydfaRr@`ap
_%->8+^?aEW$TJcrnZGkFYMkFgVEs)vj`M!CsOxXo1G4_U7C~NLWxn{Dc7d!vxDb)NHq?go@Uzm=B=Q$oe*@+FYsq?O!C@US<<}I
GQL_FF1)ogFI*L-l`ilj}>7V85`s>so>#qfebxV#T>#u{O9%rZx>z$mBtUtE1dcLnkP$x*7Wc|U@+$2t@mpMT=@8oT(I<<a=Ws~}
eE1)j9d|p7ud8B^Qbh2-fx)g5!^~|y*hq=3v)X(FstJ_FD`+z|mOvB#d*Dz8)H%aY{Ngec{K>h5buEm9@T0fuZkox%ngStzOBlR<
mt{xX}0QH)jkJQgC#_IWS1=M*GC#j$E9yLx@!IJ`i*|%PQ>+Ho`e?L7g$mVkIn>^vVb;NTUx9$npk+D4>=1qHmSH7ypvm;7_Sa9r
x2!HG`?AM>(cxk=2flgQ8@;R=*lH#wOvteEA&^4l5e7GFvMR?UzZs@;%D%8yuged(stfkyAVALEKG}8JgzYY_!x>*ynBJ0oguf2C
QG?cpK`6lWOR$zy%CMb!u%E)4yTxmPsy2$7kGf3$Qv<F-}@$Sdyy?ce<k2cfIcTsDN@_tf(Uo_6dA`Wl5hyAkB-bk<a?(FFbynL6
$62wy717rZe`)9B;i$#eKhPt;*#Cb9HSsJfv&YDa*lQD^XeACIYeq4Se5a$&R5#1b)ZJ&Vf?P@R7%rucTUmBUh?%&s8>gsdgN{qO
y(@%>jpPS1`LHNU*uW60Xy*bECJWJ=FoVQ;kFVUxQh|`C}k|Xp1O<b>3w7)K^J@e&jvDM)Nk8M~h4SL!r7iV3<c`v?^aT)4vO6<#
G>_>@S*Tl4tSk!m90&t{?5W?24L7qpotuB3hhkmQ8G#=1A{^UG8!!Q5Xe(Sa6b=n{5+Cgb&`PCSWY!9o8KYorfzXis<<s$o&GapV
ue;8x0${J@5qLkh8iPL<W>G(5WW30x$QX^ZOceQF-+6w1&*6ELX?Q7niObT_Y#otl<HY6x-7)Wi&9Bn%3#zv?|0ug@U5Y_@RF4|T
r0z(wv>Kt1KG`CD8v7A!fDVv!I0FT&fkJh>3(0Fi!$5Lw#N~M7dmM(tQHJzPk_3c!Q<4xOed1B`@<2?*-jZv(6bEnifNSM*ezRQd
NLk?I-Im;Spw!LUgf1sU1dnN0(aq)mTvc=y9_<g9uv<CDBCTJyFo$XJUP4dOAc9m^ni>!IYrxdp4ZZb#vtrMJWdOy?|;ia7}OUSs
4@VHu6tgJLBN7BVp^hhl2s@5;p0f0(k2@o>g8Lqn-?K&CLz)N&3k$Ie97NPWb+a;gJ3Wf-$gXf&9k_nW4Y$SE0k!#x~#X&_Xrq4X
7v6yv5Q)u0ZQ93tK7Y$?@5ZrZ-
wF(X(xf>&P)6eZ=%J2GeQg9y0mmfc~8W-T>-sWKYlLKdxIf`*ySd&Uk?0nL?hw)8B#wFS{2@!)5-3DwPr?7#<vQQ=IG-By7=mub$
m}k9EC>I}8)KLuZ4U}T(UX2(^IsRJruJTSlMYFWenK_5GQTskKU2>AW$jC|jf#M1TEZ0s%m#m|kgPNHSd;ZA@^_IL;P9eEl)|gm@
x!&^GBz&7$=|b{l4)Uh$qSh5gb~^{$RFXLwEBK-L7=O-L%9udWM98?v#XC_Or2&3QSuEv=NGxF@h}nc_X>Snw#v=@CT+eL2!D11U
@z{K--W1Jbg@>Xvzq99Pv#jxeyw=Fqh5CDCD_PS==xia<RVvzToz)&Vo~$DyTZF%K(6qEm<?F1+P9wRyra!Z~%CM3(zqNRv2_yNk
NwE_RNA#JoqQ$IbLNZ5pmGjt`u(Yp2JckwEOU7ls!F3IZ<gxkFt|^+4D2XMlTlHpSCIEIslV`25`MTo0W|PSU|LB3Q{t@(p+#RN_
Tyd-`cYRDWck#aSTx#SouEC!l+#JE?fZ^#E1HyK*MqRSCZ4}U+H6Hl=uJpOU$}zv!_T2I49djkCYx@=j+CMcuvq~u*Ms()c3r^+;
jhA0(z5N5>Z_=4c-_hmLSo;v+FYDn5TQ`>dF|YDu1r}A9?eqkGc`*+kZyKK!5<X@xra_&m5u{PiFrl&}a)n9Tc=P)<x5XYTF^0?1
DJim*%t1=7xCVJDDKbtK)YQ*4=uj3jEOfQ>I~C))A6a~=S`hrmDC_f^zH<~03z6l`?%0-t7LN_EH`7*52^BZsJm-$woZ1jVjLhmL
+m$2y;Hsi%<!i0VBY0X!b$gZ%&U0&v_S$&v&Hj&T5dNCWr`?KA?5i{C-t_*Z!{7>?E<xh`-665neqH^WI!ha#1ywOuN7<g58kWkM
I4ho3+r>t2F^mkH{pM;Gj-c0ujF@5BX%tF5gf%f&D=yGI`)!4vY*rY=af+Ek+H9oXbb@tf+MTpNWxl#er(=Qhqo)0SbF_SWHqip?
<u*+0yQJ^k5u>8k^5jc1BS*as|8jXL`g`8#P17xQcFY?$s{LCL`+Cxb8pE6OK>b|jkw<m~o-cSBmE!aBC)^jTSeEe1h&jjpfWGuz
>bI_1r0>>{S&c<&rgv0hOS)UNmwvF2F0-yQF>6TSCNgrS@i49O8S+-7ulCIlj>SQXP^MzgarQXxPNfn*#VFz|rY{y7^sy~wn~l~g
LetReK!J^vu4`H%Tr8TQT&OIjUeMidxLN$C@RO&)?$nsi-rIRc3tE#Ru6u~r+YcZ6?pwUeUW0d~o+Ev!rp-&G8+#Kye*e6|bM|mi
NUcj0<7W@9x*}G#?y;?OE-e4E<5e?4Js_XL4Q(;_nI*mZA#vzFKQTkGe0lk^<}y*A!YwPetBH~^5bNOT7h*t}lZ5Z;Dp35E-jHon
q+_De8%9O8H#KLCJc94SCWv&Hv#6e&R(yV+HT{P{1-?^1n{`$mjRhz}6n81>P((6GIowRB?ZX&O@oAi=kpJ4(7)fzJ+JE`bQbOCE
eFL2FNv<n<=YQG~W~^aMSyO)5EM$BjQ?lSp|1y0|#+=V)mTwG-6qR|GC+!^4IIwG(l%8Zan7Ndm_AQ#4jtHcuhpq8m%z8f`k(L<c
>uk}Y6n_#qC??=C<*Fgpdc&eplo48D_DS8jT7139m`n9qY?5_4^@D3a>Vu7@XMyePOSl;#lipOW(cCB9j<RSEDf*P#RD>}=b-?$?
yb!6*B-SpmlxZuyC(xIL3omq=njWoFu-!(qyB{;XqCd1HwVfe*FZtSG3|z~z!?fJ;Y%;xPn48ltu(mi^ScO$jt+sUj5dF+ni()pZ
sp>m-DSNf?gO9G-u^N8n=j<Kbtu$q$e_^+opQ(>&nTnz2L)lskac|-fjMn1rB8jJOrC*aK>3Y$1(GV<*bKbySQcj(YiIj9Oi1JeM
gW@E=iRNm?pa+z%+b>hC@l0SYua+AtQgLr&7;6XhAllv>D_tgjB)^1GI^Q*jrLuuTvRuwQy|FzuAiUMA$yiq)=F=w14KyFj%qYb}
3>+T09Ul-14kY6|s}Z_m%5-xUC;dTn%>v}g?1oyR4dQ=`&P+5liIV9Udu=n5xresD5!~xpA#pP57d+5>FW=d7-|ne~Osg9F2Ah$y
l$(exUMd|zms6YQACRkEO3Dy=E$~w=63><YBOgHptQhJ8q_%Mk-ZU^=(I~$!%T#QnHX_>SGU^Med!v6J6Ze&QX_{&JXeO{WNtPH*
Xwdii#3&u4UFD#-Z&;FNY;;P<9kkXl>R#H)?O_;msK@c&ad}5=^W84V{IZ6iGah^lc|5+k?y>FHK{!v#YSt~!Id-k#Nk{d@jT|}Y
ES{#Z8YyhgV~p(oWbEga+jM@&zF{A=s?j-G3AAK9Lu8B`5gW>{2o^ADoaWAGS|~mkSfjcFadLlUVb4VAOnf5Uv3Y&}a)qmMqUaW9
h`~zQOXW-1o1S_nEmT7J-t<hQMB3W|Ezi)`dhOtJeZ4wso`>dv5Dji}s0a7WlwsT->teV+Dr32!hL^a*4PS77OD}V$n>q$qoH-J(
Fz0lDyQlpq>&&gF$#;YLsoMrxeCz0fJ`IGwUifjLjnwb>xPVX}xG8Zep`Veook%|4Fl9}tvWa>=P1#-}Ywq0bZAScj#+UT4?BGoU
b2+OO6_kaFyR0VDd99#4y*VnVa3C1t;vqC4z5?&U#wndeH_#XICatVLBFZ7KNGd`{qGsS2<$V7!3R6&_XV&Vd)512ACeq70X6laa
PVX6GbUJ%`z!KI!&L28PC>xm^`H85fEqPiqan_OVQEgrm?t)K@5s^iXQTn#e|5<%HNO89c;iqqqI^(>d307sDFFtpKAhwUPs9u83
xaHfQ8X9Kk%x%ivA&Z$9@aDwIOIIuL?%tpU(ofl5SL{UE@g*w^_j|@sLz6PJP6v9hjFn}y;YbbjJ8eD1pYlc?hh*!#V^6Bl!>5AF
%wB0T#RT0dKGefz8*3OK&whXOrisR)zl@6wYZS?4KYw&+yB0@y6cJng%0}&+z0@Mf!uAz;V3k9w=k3VaC!sjcoxa`M&_Yl!c2$9k
>F-Cq_O4G)81Qc1z1@KDKRS1z_s6Yz9ZeIk-?*he#(B-r`+95`w5FGK!9UT`PS!tV#olS|+rmc`?nYxMuYg24O?=R7bKQ^ndFJ1T
+SzVq6;ZZ=Z2A&vJ$i<zkXzGwjg*{o0}HTVQ50$`Ll_q|GlkK@@$@HJW6;BmUpnV#-ZORYanTNA&rH1g-nDZmBg?u#e!9wa>mxgy
H^QW~FjnwzYGt;gre*c7+3N=`w9Im~6g}}^cDsn4I2g!cLQ&by9mRp)+V<3NQCDYvYew4!)@ie>QJt0p%NLqNDiyNo%DaLc)L@xm
X1=MTZ{9TfFlu*@=(6wt<B~p05rdXh-PEqL3lB<n)|2d~j92uaTj|wuzJ^QtXk91sCx(V}3ynXt7fQD57|1{#&_AMISWLYht(60g
T6^2}cSXt1;&%nsl67s~w0#yz_iByoFH`B&#!hUP;Tm;K4H;ciq!$8}!SBa1vR~UBvURNcR4r_aVP?549TXRYx=`j7Q`WO)C^alL
Q<iD2S9)frIGyv&A2wzx&gy4;8Hm<zLFZ`)Vuc0c0kJejg#`Q~@zB|-^U~-#^HE>F<V>v=u(B#1e%f;Czz|SLOH@umC6aUC1F{Yc
)@L%CrT)~(0LLOIt@2yQ8CDuipK)4~$GF>lUw5Tq$-vbCBVjnjm)gV<fh^t7K~rUMHKF~h<jobeGTWNh(lyEpx~n}_MLK%8V9O;z
3hScjAARWanK-X3?4<i(!xLdi;)h1@ra{gLQoG<C23rkp4}US(ZrJR=F9M;mq-P<1Rhr6)(Art1XhfV3j^tYpQLaR^+3Of6V^-HU
K@<I6|2ds}{rQSXL``o&S}9&Qpe>TE0IBF%)@LlYy%X6+S&0q<g}5hG19y@a&~7j-!L?RT^a;KUN7z4DpAiqyNb!Jl0&OCd(s;|^
T9wgvZ^7Dubaqzn)4FilB!enn5qdv4sqZGZ{dw^F$ns|{=FyXu?*4g{?KjkP)4PwYHEkgux$C~;yg6f&Jy!N_H!>SlP}a_xCz#df
)0F4H*4fdK_Ti%562CnZT(%vXudtEQz)bo=$vWyZ;apk>eW2~2{1rAw`9ygTkEPATuFBS;dNe&`c&jrA$D*+yY#tax3CD%vTx2Xg
2jAMf8@OW0k{`-jim~!okxV>8+^I~)J~kY-+$kLX>x*W*)=j6F;%QYeE<R;pZnN>j-`?B44SNz2C{1zI7M;h-$2cFEF&rORw$Nrv
>KI{SsY6jw9<91b3%&!_CUNWp@q^l+jQg4azvY~R3s!eJd>H;CVet#&V%k*EZcGF^bk1Nmz%}~wmJ0)Pv)}Ehcsj@dzpz7;dgVr`
v+Or$mU}T)H$4I8sIioXc)!E|pQ8v@cF7#&j?7KX&7BK$KCt<el9r#eQygz?ZPunrPY0^JLgdC&YK;Ov`q%*@l!K55u7@vXM?JFS
JbhN_A1a*6y^6SV^ZD9bn`@EWi_X)zY-B9A{Lwb<s*zu~$x&aqFQ*#>9Pm680DNWzyt?O2Y-D9_)YAD2$x{a*Q{XwOA$7Y8`6m+A
@;NixofvU(>wn=qJLh#3(>kQtex47m3$8AmICS(fof?`a9*bm%ltzAUM#x7$+imG^LeTj~tJd%d`iF6w7KU7)7)l-RsmObA95S}f
Ng2}$Ks-hPpZX80&hT$%ETsUjYyg#HqUH6r?dox>lpS<9ZVXdB?&}Bje8C!M8=UXsWc7S}ff^^muPKK(8C*3^0EV^WJdu6xY&hS;
>we<_$SHh0E%E58?Vs|frQ@IeqqD#%BnsgtyMXSYn&lRa9`VPrmne$1na7!zFU&M&d|2CbXE3!4;jfs!J$Fw7%`tf32JI7gQEMS{
6E!G)ccz#|)-@`oV)Yu|ssUK3{4GlF&QYE9J=xr(13;0|OUGC1cVz}kJ+4f{5{2WEt<~eGp6dCeqZ7>Fe8jHeKlAzfsByka!g&zq
SD_jwJgfNQE5iTfqIw-5EkFRkC8g<h|8krcy(z!L(f2EJ+mDoH@M0dirph&9)sSfuI)#2Qx5cCB0g4mD<E+M5>3w5Jvn{l99!&ev
X&G|RA+0+UnL=ZAjhFs0;@Lh|3>af|+q8~S!psoDdM}o%RCH^o@^?pmPYVEwY`b27!RJ2{b=Bjn+V<AKaTIIyxcN-=eDCYKz2JNT
fAxG1PN;ECG6fM3=g(v{P5=&8SPZ;w+o?LoKLV>T0H8{H_%Oey8Jiqj3%X0Y4~lZXZtxy^#rDf1TKB*m&INhi_Fq$SZTMZ2`WFc^
jK0(7lw@!^tbBj=Y1`B-`^R(84pby^$HGu9l}THRI8!T>oK8bYs`T@S3V8Q8)+k#p`L4QtCZI$Rf5r-!tizVHzC#N2IEgF)gX8-2
)#LnX)$@5u?+u3Y<+-Tmt146DJoPnwDa5JAQsV?5Lua&Lf182o4FA0TJK6xS$}L!@Vm)V>Ehyn!(-<QwW^a=3En^Dr>PA##V7ps!
UiheGItQs7D&SC=Ynbo<@EATCoT^r>d%sc_A2Pj1-;Wh4taPQ!Ps&iO3b}{qDv_5Jc&x)Y5dc3Z)0Ms~is~A~dRZp%%>?OI#%&#=
t~pZmIDg99J~(bErXF{tM?K#;@fb@uU*910e9br2IOC{1SBUe4lNu)gog-
cay!UYbsJd2(vhD&fH03NaB06gv&a3SXZ$w+IN91=#xDOuL(!2KagO-zBGgrKH6v<C$Os3E=J*B`vZ0d!wn8N;KvlHF>?3_g>kQE
@8VvJ0~!fCg$U}X^QhaRCWU_94&Oz2B1btd|VlAyZ6<_%z2MTmpOB=*Yo&6s*zs%$<2$K@*2<5*PneA*ov&2T;~wt7B<ug2-4|Dq
V;Oc<fY2|!*e?a9{-U&Z99*Qy`z|MC{y{<P8D+?obAM`^i!&DLsp@sgEGdq3>kkrPr7ufN)|PU1n!7ap%eMG5VmqPXsRdi(1h3|f
a9%E}wEuxVJQe6pe(d#FqUvt$x9oHBqG(C#BATZkGU7&=p&qq<A5TfTzuGgI-Ix|Z(IHVRRXn?;$3!*Quf^*9@bdcL)W-!<TTyRF
sp<@l;`9<`&nL!3do)i~j=eoq+1`BN}i^?FU8YxV$4eOq>E!s`j+s`Mx6jcF(c#kSi6{MX|HKZU&C-t`E7>d)5>J%cM1$7n12x5?
LXCjKevdae+Bo-fZx`ZzE|(WN6&dZQz?Tv+pD=WxItkb6*eYOwnxN)N(68&HW%VlGng^AYPS{KZu~OFR+HZ`SWokGn%#1K_w~rFx
uhiF&>SL7F9;PkV%VK8H><&cj)sPC=Y|?bSFrtF=D*za5NlKd(i(yW&T4ZF@#?M;=(i?VEp`>o&HAdzu-~{eIvk_s0D9TzS^%fZ^
vK1k_!1BZ$4Q?zZcHeu)ny#F`+$-f;;hW;+GUGSv?%VWv!qM)-;49)13Fxcf3|zui23Y2kVg#>3C>QdaMqiIk|Gt@W1rJ|=w4R0B
h&^IH(=XH9*xIj)rVfx$~7-RK2v*)won+@Qc5*5v)nSYs_@tl=H3%le}9K7HSB+flCi_QvMve9k@QdfHxEp_Yeao@EHd3183I<<#
?avDm9Ut2@sa69v-d12@kr{X?+(idUTQwzsz}Us4O-X=wS^Xr*z6HwY~@SNPN96uzCHbx0G!H_2G&-qHzuNV$*mW;&BT;5@YtaM6
h!P5N%wozfIl41nVab8Ye-ar>c<N|Igv*d3q^8gkxz+afJmOWAPS7T;~W;f%!<-P#ZOT`w5gX6XcoCu=jEf7(^M$iC`LpVynFUo7
*ZPtPrs2U8-DgpQ*=)2j{||H?b(M(JOQn{_#J!YOhG+d;S3Q`j`iv{%C!+O^3jB3dAMXEdAE>k<-pVnDwoudL{|XUW)tttCa;=xh
fh?|pPghC^{<=-{pCPfSikI7KM#9|9p^#S)kYoTn3-rX=%_-=fX~&VxQg{<NyzB_n+h%G5ppz<d1o0qMJb_AdH{RRC;l9p^T(G<w
!{#-*mN-pjJ&ie;Fo=oD%!_po+<INSNw%Ok;Gn@qHf(ECVndtXmEdn$gq(U@`Iwa|Fi=S?n>{#|H+W(7x|bDHxB%xBn05t?4*KUx
(v0UD2+*&2P4XUt0jADyU-Hbz^wpeB(sl%-#~0N>>E%J*}3D44E#1>j*ss(0n_tF`l`^+icxxEylnUKtjg`JUubK%$yU1rnHtX!g
&Q9W`VgB<1Qn9F{;ImeV4gt{|ij#dT^Q2+mXU#iZ}HeQzkEIsiD7LbrRK)<1lDn^DiEffl44eD9-ob}8odEERXRxmye_QJB9()`D
hqE$soanA3{y64UXc?8TG{&OlFwA_19*4`Q%zBMFBwj=fZ4zTyow*?`6>Xyf%Bmwq#u)BURAYWqhWp@9QE=FP2Fy~FGb#wH0gc8g
&>q_@vQ^y|oasLfQ@!yRqNrCjM_-~ZRucYrmKb?@Jq^a2UJS1BT(0#*npf{Gmr7S`S?*0pP5S-b9v73<n?U9n>Y3o2L<Q9zX5I|N
A2%-sK6=9mBXJ>Nc0Hi3A~c~5)qxnXjr51Xl_4IfOk6yk{T5Kr~AF_$uVXwaGRaMKp~;6T~J-e!ys=lCWc02oS?8yVkI^{*&z0Xk
x5w&isdpso`D6A=Sprg0M1NfBfwb_`^71h5^z%+?u(PsBw~2CEIL$!%~u=*3Qk(9joqU>w&NOSD2OD%jYdXKRORs=;jW8FG#AFuS
;^x%M|L>ghfm-*{IlnV#NVXzFQ7g!-YdJ(cAAV*0^YY3c{Q2-Q;e_LlaQ?My8}gQ=EAQYa6{4b!L#?Mxmvs7!g7#zH>417YkGit%
9uH2DC43-%pne2?aRz|c#PGMse-b7+pFYKaTPpYRg-fwW@J!4+^k>!FIn>VW&}_mL??By6L)Q~u;Y_y9z5jND|xl{!TAtLa~lc<D
0C&siX1cq!G^#7j_sdOF!4El7XG^mI@+Q%}b^pnjO3T_hY_$n=B6!_*JUDO5`u(8%l1F|{-dGu6@+4$6ZEaOV7pGkJ&yraZjFkPo
ZDEWAI?_;80X`2au!xc7e-d<ZyfVy*#zYxo!#V3<_@XDgpqXa2Gyn(&07Bmwqz;_66s|AN_-Z*-k+5x0JFHmf@1%W$j2&cv<cHN;
ET(}w)&>BR8Tx_c&GI{X3kbQ-+bfL0CE(+eh<dir-R>W2}&^KAyVG5s(r#?%jYS*Vu2u<f`6pQ)vVxT%&l;wTRmSRs~=GkM_XO?g
;tfqaNGOJ|h=#s^Ah@&SO=ykpM)$Md`iVsv=ah{`ROJD!%=N$1MXhb`!>2_qaT!Un8s33EJTEek0gC_6J^uI%IEtuoKhX|nBiKFZ
#lYnOQml4Uhp!o$xx91G7c-5378=ZJ`E;&PAIweFq1cy9alp~pVm6D&Ld<=TcEUSF33S3DC^Gs~45J*xUfUceL=RZyNiWO+BNH`P
6mH^taL<I`G;<iGqDA01@(>*fiE=~MgFj_(;mEPO5%E<a&o`NHgT+%vy+7A45=VS9*uqZ&6je*bw$b<9d6S#s*B$LsNYb1zOmxWB
zOz8(x!_tkw@4d(drIRIL1H`u8+v12M+c{hj#&3z)5s?aZ_+M8dR7Z6+Z-K-DUZ4ibNNj1qVAW+ngFbpoP2YaPws^>R(N@q6~Iu;
DZraiSUz=u2a%$pM4A`x0Ubem-S5mC0_(7EAX|9JLZxN2i;p5Gv8O-$0;F_uG@mHpUqvd*Sx;QJ%OAgTH0F=Y7X5ho(H|6T><8zm
Fcp!}^(L+-rx;T|?TN$dT956<6mlCME|kAn`mz`wMr($==|YiIxaDb%3i=g$=%(wnX|t>kWA02=OFnl&Wah6i|toHQI9)mq(Hv&N
{S@^jA<nNvNypHlnrnr10=*|<hxuIo=&Q)<f6aNC9lj&z)IYv_DS{>Xd$<BMd3O$u?;SY4eN98Oso`Kl<3S*<^eyKB8Oe~(``aPs
&!KO<#fwy%3Exlk0`*x3Kf5r?n+N0_S|G4Y{KV{&WGw@id-cgSV){Ej$qmgQhpzGabS@19xD2${R3PrBLYkY|s|>@rF&wQVTfW8K
;^SX*ZH{e!4Ba1)d-@5B^+sI8BBS@dqs;Vct7R)zl>+i}X*=KC)gyl!Y`hTQ`D&%(KN=l+f@mKJ`CK4U+wF3M)F&DN%pRUgC5S!>
OPswCwbBomzFM0cN;PH#0kM1%W3l*F_~&fVhplItTRISbiIx(Z7Vb~1aeVJbeFcg#NC(xv@`e<T%X=pajpI_X^=PMRAE+xttW=n9
N#je~GbC*OQT+xCiWb+;OqEI92nTQWNTf+)S`7I59(=2od_x&C>C1NYO!50V!>`XwBiGCcpRWp@4Z;DOQ{vf%kwU5-*5csNes=k#
roh5Pq^Gz)X`x*z=V`OpU^M+v5A0h8+{#HUYsU3H>3-H~T$+mERB3%$}1=lKxJQeP9rc=<JCuX+_dzHkm`(es*au{PKSG*Fz&-LG
K-MXN^kbKy2Zd8Kz5tY`hMpIpagMZk~xEHjq%N9{=SHveUIxk@s2kNH%t2R=`v)*pjISTnIoXx4IvvzjHvUAaS*rPgNZ*_aLXhUI
P?Y#75ba2^vXsz1JqT4WrJZ`Zi+H#fPq>+l^IY<|{|g`ZdT$09fvI>!q8v~?#=Xh!+==$KbIt@)__TJDm%c;6SAoer(VVJ-3=yRH
qPJk{Gb&hnUQzZ-k*IJ4ppb)MKxzolDSnO93TrLN$3PE=RScJP^2HKWz6<bY6T_uXl?Xd+%^9EPjRo_O@~^HH9j>(*^VL9D8+d7I
D^yKPoL8F_;(gQ)ESjbAj&UKu#)s&up=iXSQcDZC(tH1UrXu{Gf^fw-g3W?$^Q?&Pd}kBtK9a24K*bsO#nRoE6?54;6Vz+JeXw4T
`R7GKs&P-;BM{)+touc?Kk8xe)?0mr~~_9s0LyU?73bHNEBmCzF}i7%8p`IPGo`;wQ~GW@AwFFUyQp;96VCVbilH7vB=*pcZn-
tBs=tKgDqC>ct`^$*st+ihL4hhd78r;o)69E14pUn}!Px}&xSg5pK--OD&t-NeL&x<q^_w$g0AF;+Z9Ik)_q)?TKxiYD_1o#4wmh
u{xHf7-HG;p{P-)7Toz;?DJy4dvA_T+_{ktNNYjfGYeV@i#UEbHrz`lMSh$z|clouovkkV!N8|Q8s`LR^W#*J)B4C;BxX4WeK0Mc
5tTa>Z#4G+sQrj{<y*@hE-HA;6~2mlB6eA#a_ow(Y_-VwIonOskH_Hl|tS(1W~E_SV?bc9EG#Zs4@DZ`gL{D>SKCYTQciDQKJqqr
mL&EZ^FHdgPJCrcki_B7*g3skf=IrGfBb$b>)`hMb)uCzLDn|hE58VogJUzILUk*_n9QJq;%%W(3+pJ9+s@avj@RhyQ~#cn*Q$B7
<k(DpzS98oOVCXaM;vxvsu;o#&T!XJ3Q0!$G6>Zzw@7sdaOG+oqYw{$iB@=CI_?K4F$SHIEeg3KBVjVulj40B~?Rhz<t>LS*s{9s
~kjA<FVc3A$AaqBBV`a)Dvno%z>w<6zo3L9dlxh#1^xfupQKGVjXq9u~C(Yf5*Fn1pP@C1<XVtoW0af<6vDIxr^OM_|{bjFAyt)?
^$N7Z(51VMtrT-5BySlIo=DL9`cME*NHtF(lPt|Yn7ZAsKOL0zH&YWc<k_V`nlhY+_Iy++o1CSFDlQ$fFnKaevZ32D1(nSE5G@qH
h-?Oj7fzTN2LXIvzb5Xugnpj*MBd~%FKEW`1%N8c^IbnZLl_WgL5$d55m&8lbkQ91G|k*1{W}%pKX4M|F~q4*%RBqnyp|9L9m((T
7pa1fmudhT*&fb?E(96Huy$nSNXB_u_{=hFwu|%W{?ZPWvU1$@D;qTSOxnvF}P+ktIg~lzJzz8(^vGKoCluidKnHF3dQkm^MWm<r
5%{}Ub2zft^0lsW;XK6o)%y4BC=1_C--l5^rp*ofkgUqPH`Bvp(c#)#F4p#HHC#_OJxg}U6S=`Jt?y)+bgTG)XTDFoR<Z}Wy<FB8
f1qT_74C0RS~{q=izX3*|dn+U0<>Vx}$5*hu7vWuZaO5_1_NyFx|ZGhs<>uZ5EiUtl4GyM<?IE<1vMU50o!^T5KHNBeGfXeA&!hq
yVqZdTs&bLdpH+`5nIawC~5I!zMua*V9q8QQphwkYQEtg=fna8`7|7n-%y5wxMA_adnSVt#1s1x*uKNx5>tKz-{zQn8EX+0O(GhY
XLxNWvx#wTV|+&(3z1RN+J3EMkMc?&&cm0wWRYv#{O6<WdC{qvX3bk`x$L*)LVB3|LkiBKc+zVpXM|8nUCy6eHJSx1OV`A;zW99w
zMZk@5P_YUh*2sJL91IL0#L8){@CmO;wuL3p2kCf1W%1w=Pr`_kP04q{dN2r4|l9GK({sF@?Dys%DepX91MA`o=f=bB7Pv-ae8uI
>@a}*Lj{i(%V{?0hTr0ebbxc9q<Rf$_mr`+4T`{wRW*)4(+*vAc+JZvFt+|0E4=vu<uuHZ+~P+{ldtv$wBfbtdV@tcSb&`@u8PzD
`OwZk^Q|j$i8JEW4|*FQ;e}^@C%(0{vT!t|73dxKh|}1SjD?;8v}gkJz3v>EdbcU?ac)sa#W6hy<wU~`J=R;j(I7pn3m$&5Z@iVO
Myd0q2{w{o;W?}0p|`-RmUukoSGl$6G#1~S;D#lg+01`9K#>)s8q);I^p(6vytcSybta)>&-nSTENc4`O=!^+&Ym>v0z>x*Qn{bq
ORO<m_pwQ{6jDa0&qYxx)XrEZEY=wwmj18)0I~-@=H`mUe|`?)s2k&0G0FO<1ZNd*96GECLh_qQ^VMwX5l_!=obdRmjl8->l?y<$
&tZNbk+ZbA}mu@0YI?f{to~GS$FIJI7eMvICbJ<Ff_!=?JpL;b~pFdrzI7O0Bhkx_Me22^{o}k#|4Ml{!+Sg_Nc#ccUpw%)bO(HU
%l+B;w!$H-O!Gkv0rGxW@+0Db)s9mY&Z({V|`&QAXCT#`uq5Kv5Ql1yKUD;kXsDnRj%}gumh{7f1WSW&{eqFOvz_8S+GgI1&5J;N
Fw>OIFcVrGV-CeK9X_+V?T?B?63NY?Dy<o>^}x+pNq>G{1f{i{A3cs&mkE6X<hzD`4714NAJ(P`RK+=w>=J)0}$H&e7U3F&GsgIY
`t6AUAtbGut`kzFpsn8t68i(?%JS=`E8`-Tw^sgy440>Bq(LC<xVnO;T|VGv@3Yq`BT6rSC0-`&<q_(Pk4yB3$k!$N(l4FS%MSTb
u5dwh1=3tO)<BIpNk_V=z$9{^aq0k`nP=rL%Et3TVM@paYjCrMDhVRlAlH~@^g*OSgHkM|F9m}U(Q1IcWN2?H`{H<`*sX|jWxo5v
k~E6Ucumh)Q`ESJe#-E9suX!$8`O#-Uey@>0KGpFWzbk-^iBN)wm6gp3XgI=xzxm!wp%TCHgYoQubVzpQ<a=IbtX2%%Y4FiJMRYC
X<0Mu5%uzf?aBsY^<y4g-c;G*o#T29^iMj7bXX(<XX6kI!<{A0<p5@`(6HPK`l9)em;O7gXmr@t7tBKEx5@_YwLw8fi-004;qpDX
dKBe#~Ar5)O^-<oUtDVkp1rf*>^KC_P6jk#vS$y{`nk)|0xII_b6oW|JL<&tCkyk-lZ!6$i2TxkD~GRBLLL(f7yYq4voPqC_kQb+
QP#=(Iwe-r?u!up08()^?3J;G`NNe0OjN{_9M<|=@<~CIbs~n6}4Y#j}hPwdJ1Y>YX-
mwP|t~=64)fnqaISZpp9%Hcj0Y@Z4jq+H;$*6lRRg_i}b5PB9HceA0?q#L5Oi-TJr$-8rmBe`2Y;bTi{6Eg2TuM0C#+ak+Gj6K=#
$<$Uare*mr3BLSPC8e?ld~ukMcUH{WLPkM!y~xZ7Fc9fbIwjn;!{Z){HjF!aL8@;}C$!lRoOmcO*KNMBQ4L2Bovxw3<k3y)*g6EV
e+;sZTr>Qf}MwBCF#?s6-4ow;{_^@a*PM_1W%;*pd>ZH`(=PJtxbM-zgVW9H-{%mq7%zbByXJ8yw*rr~t;w=VxLlKl+5XwOry3G~
lT;ZnN)FM#7@e2tR40a!*xz5_?{OGzXjsAJ@3>L)2L@frK&JY;{rE3*GBg|UAMPq#kf#^86u5q=^Y;crf1@LT>|bvP`ON)NmBS7X
?OLq0NNH+R{b)stmG>wCyN9eT-D+>4g|_Ii^nKWLL|?A)(1r^QJ!&vZ_B)PP?y-npaUek1pUKb|!sBFEqK?F<w`^em5g^#Oo1dMU
FJjPF<UWTD({0{V#cR-sFT$nWg4fu1+bqDzwXIGGWUMI_d$BNB6<yl0$c3Fmfj=P$E;Zk~pUdzeBt=W6tfmO3)$?sAu_Vo&>;`B^
#7gOs_Nkm~Paqozm2+D>*l9aQpgvGNb^th<Z*EG<r-bv9tBO^nM#e+O~Bu*2a<w`wgUZ(GNJ-P}#>JBo(Y^yFN0KdV~YiT(CZ&p;
xH*NxcW6Hn=@f-Q&H8~MhnQ1!068{u?%smTC#9YH!v``kT4N>kpP$=c9SJzx>BzW&nG<(3ETb-Q${__gc&+6-~&pxDRBX0Pi~D(=
0wow2~&Y$v7|dv0B!Bxp-Tx3m@0?IxfP|8EsmWr+M13?1kh*MWSe@Qi>^mdST!7#ZsgK*Rz7>^taDNW9t{fIn$cdj7K40N)>Xwl6
t%CAW_q`4!3^D;qQuN3W0ABwFb3qC(NUsBQH>fw(Yu)$CaN>a2vcIATP3OOdY7BcJTq))4poQb&d5%epfUdUQIh9q6fNlO<x~8-6
<}<>%Iu<ZH<bc24J4ZCJ|ykp7`N&$4eMv7$xfkZN~QkO8u=g;wA35!w;>UClYe+B^rB#`1c}0qdH!TFYdj`svlrtF-i1Nq#3LJfI
=-sQ&7M<?H%S8{$uWE_bu`Iac90@<>qC5Ucv&mi|e{PDhW#6nVZ?B|&(;w!wmnyQl`u=^5ARX&fKi>C>^#t&~%756V&AuUOWRLE}
t$Uvh3n&(HPbS4{C(X(yOC`alNqeTb`~IZ0~reZZKmYZN-r3GD#%p`&-X<_b+}eX;;p_(!W2%71y!ar)9}&OIge!}qBwI&3rvR>3
tbWeYL!=X89@b%S{9v;#aho=2Nb{7CSfZ4~Y|SnEDx5kgDjGhw3oC1-lWU1^Ksq1I4hH^*KufiP0p96Nk6CrgzCXTS{Bp4JOyw*(
`ldE5mxp={7=I_svOrSvT^%chlUjj?p^YwtDt)T9sAP7sOOd)O+g8YhYJSa|1kKW)*i=A(8K{+(@34|ANA&(MD5Mu}(4qp+-;s4v
o<nh@uJu~ApkV{QMfMm2w0@`rcmI8)8X+B*+SjE*B7yR{VYeLeD7xhU_m%qlD+?M-=~;}k6J(4P|jAor=<%xpA?&B*sNl=yQrY4U
vy^L2816c|nu@oWJdJwqbBFduH9hokaI=5y>HD|=&asdc;`z!5Bi3d*SO#hQYdb811Rco9}&sNv?}Sq)AUU^TNksh?yu_?viy*OJ
%iMc^#Bjql*D*MGyE!R>~8ut2wfd`PXOLa`atY_>p<LVeJ@FrL;oi3zrh9SvaRFsrqti4{GhN!UzF^Yb;$-HAHQoBVaUlg8%3;Tu
!QIsFW(r8ZA0Z{<0N?bRI)Yl^G27>@dVtA10v+{@JOdN#{b#eTz=;8K1sJCcl0qMGl`4{Lc3O*QYvE0gj&9|;1DM&SmIwXP3^@;*
$RsE#z4^4=ShVTW`-KrN(w$Bg=10{QL;GsQ`i$@j*t!S*jYYLRSuz@y214(kF<?y*7uk~N*&K-{Cv0BXTvEE-;=W`ikMcl;x41@7
b=Ai;j(TXfG@g;aK{J++aF2WQEbgqVCy_Qo!-y3+$y4IDrn!M~6(tZ>7%x+S`N<2hp@m}8hpCBbk*U*bIbi=at6Nu!la#yxD8Ybr
_?cfzYva|4M*x^9I0XFSDoMqJ0y8mqE|Cazo2qOKiXe^M|AW?^TVzvGYjsNd&v*5=h!n)*GI*lMWPOdvQ|Hm8A{%n22tnjb{$X`S
0)s(Cu^q&3k=`Qp`JHtP}Yh@-qOfVXkE-jsI(aD=C+XgD344Q^1~@qPgLei2GAU()1zYuDy53LQyKM{W-~^q&l*<C;o8Z1Lr67CE
f77(WFrQhc_A97kOT<EU&fpXv)P!CgdOFp3w4*BdSB`*Lp+AN0ONp1z*_mAJ%-0GHJt*b3Frrh2m-tp;&bO>}t%XfVs+S=#s7G^B
Kr>`c~vGsN=;>@H0`-eThUTFZEr^RTO*|KbxJnBq>%o9~G0rjK5}?nAPP>*#*Zy-M5^Sb4l9E;Y7tn<>=q<E(sYqF<W&Js+Iqoy8
wghp|xX3O1Xq)u5Um!al9H=`_{6J+%)@hG)r0mY9sddt-A6ly@gEfLcSE@?MNDfpaiEyB!}#O@rg85Qu!A1$Ggipvm_wT_<mzr+a
u19m7ZTYP?6VnSS+*?(V5Zp?-mCK^4I^zMIlsgy&cnnN?Hu`Y7LSY-#V`YUlnstnYtL`2J$vA?5tqL7kqjVjstMysn$%dhf-A2(-
pQ`Pg%Zd`)ZIv5L}%Yra$sX|W4#`LOWV>GX$)=UqI5aDTpu=c^i1Q~?CuIjuljG|}p)-R(HUbsdJ4&(QkFaNRJg!yXB)J*11MnU)
=MYnlsLsNWCqP8zLWn)-c-&YwM>od_;+W>SklxZx8E)w~UVl1893)qG#>1Xh2pFA>14XZL1Z;=G1kc^4gRvhOhEonUhY+%PY~gPM
xWoUwZS^FrkNHHW#s)^bh0e~3jfwCxYT)@k%?vl4*1S9^5Kq@&Sbin|Xx{Vl#!TncOW`890e5MNn!#%S5iaWS&Xx_&axv)5!1{Pn
Uua}UbKPunR=TJ~0EQ<N^NJM~DmYT$zKpMu}QWuo=rKGPE-=n2pVsm+!GP?84#-jpD`T0FwL>vWt~J`bSWwbR7_<ptF_Es8V84S&
9d^1n-LU3*d|-F52I^&KylCP4XnJGJ{nI|cjxppAC%qh6D1?~mPJ;o{oY^7)={zUWoduB>kMGpS1F!~#5jG?k^Qll<G!)^XJKDQW
e##ci2%D_tI!=z^JSd6-^4Ptzr{R2^tssN3E31!H*uR&P_iZD2S1%NWu@^%zZsicC6&<1Jx~4ovahPE>|)jD5AyE;-eNqw-_x5C%
u3*u{V;x_nu1+^{;_<jc}BzL4>S3Guba1#jrtoSuornXFG*o@>`t6OoVj&wt-O|J3lcyOg*2Hw3{0H&}kR4a!ox&u@u!-p2bbG=9
BXcrZbooc|Ii`{-MO-C>&JqH(({p!}bpufBJOeKH=z@L`XKuxihFWf=OhX4t&@P=wv8K8cqQo27(qdEZ&et<@!c1JSL+(48^(pSb
iMnQolXx;@I3tmv*I?(Sv3;1G?Z!#S@(9He7lzang+lS#+%kC!Bj4$(9khZNx`2WgH;cTG5ApY~-lIL<8|zIK}g`SK-egJocY$(L
QaKsDnFy({6<i^|AT^j^i#Ouzcr>>)5-?%G3C<vwt6T@V9?KPZ03uio5Yb1Sxp$C>^vwseTfg&r3zqzMhy<F=0Ni3PZ+MRsjUhZ{
8$*r)u~IPc+9iLLTGmbi<&e-<s=ES^lA75ebyoEL`a{9>&GS*P3AoNAb<TIsnQi~iMLlG@A+S8I$@)HDv-wipEQM{8ZW{<=+7ohJ
XR`4>AY{G~-Yu4;?5b+}2#(URj7qvIPD;3iTb98(-8u$L5=aG0MgS1~xAz~K+P1|VOWCd3x$4JKbOMOz!=3jiv5|IV{SRq{KXo7-
Gvi*-eF*P+7ib?E!g1RJxt?(Sv`*Hw5okcX{Ool?r#N;&t+W-eD<zi`cc%Su=dKMPuLmLSY509%f)uuF$5@v7#=;AH-x5`)E)mQ2
<Upk_@cSHmVw8w}AuCkV(Ug`8IWqpqlvguCdz=tIyub|^&mXg~*U&^uIrP}p^>p|4sG_)THN4<I6t4jV%o%;uVOSd#sCj1E^&4*O
^jj?9h#>^Nz{VVfPVWpJ>Kn9Z~@<cr&{26An)$(I>_81#%U04!$#aIn5xJpgWWzcg@o<@Tk1UCU^3!~Q|9u;)}2WyB_N|K-jl3-q
fcKcRo~d+{3eOz(jj_aF1jcC<XiK4GsoLF}tw4m%l`885@H)N|fQ_*&pa*tPzty;beN0+ct~9Up^r!n06HZGZ>Jozw+ZGV21dMmw
59rzH(QciF-A(eXehsP83@P+_p4>vFVv>Ot5GWgP*iA|uja2F^kyX3`N)%w;h;Mp2)z!3KomqA?kCvQ0Q5G{r0iM-)~?aVX@=1-w
B2r_$uh<zMdvj4w1jf2S9}FKMlGZP1aq>hz;MuH;hJ5q#O~RLL5{uX<_c3VaJ`&)e40%xN;SA$PmYHsds0=g59G6h_ouuI^AbVxH
``<Q|?o?ge7_5##`{OQ1JC;qN!p8@8y1*W5D>1Ou=FxEVn53LJ#b!>-UHO#{?(lRz(+NJP^(cG3gjG#EzzUy5o1>qAYWf|zRp$bR
G+<v8|0@SZ|CF#HP4AWb@W`bCh@VJ>XMN{t9dIq3zSXiYd`v>P}K4j(&d=P?rbvdglWW7A>sWt!ow5912}Wi)$D2yb6U_v~u`@*+
q7#1ubfb=`bxp1sq*JwNr%Rp&p*sXO)TkDI0Lhb#43P5AV0NnRe@ZYLkkFc%y$vlA>Pdl<SKE^;Jl3F{kgt3F*hTy#MlstNg7#h%
bCs@Mc&tmTF*s>N8MmEo7T-rO=QnXD$`Me$e%t4d!~OGlsPibUfhx>x?BZA-BMAc`8+#bXy(dki%Vdx4B~oP%_9<IC__dXtW1RWi
lsXwWPs3pfZzyHLXFsWaio5@h=@IQr(~s{KbJU$#stbzkdZ@}*2)vV`#k0P_+6R`XZ%Wj?Y9VP!n1Jv!)6*WUyL+Z(6M#Ttt(Iy<
}jtSyD|;5<yhvpYRBg@q}m#y@(yE_y}HtI@fyUI>T!zRD4FE07c`PYiH=v-2C*<w5<FFKD2dZssR_+;$Yk5P$Hyk%81jU6zglV~h
>z^DTLr2j%;8m&>^209eyKnnK>9YxHkA3ZGaTF*l7_SAEQGw`<s6K0<mFK4Bpp-?59jP@YLgfMARpqodcL7s9kcgrkSDSh?(-3CE
2fw24GGpiQxbnHc$kDT4E$+~mtY*G7ghzSxC@+RKzRNnz;mciNe-UsfC$dXy>1uy@@hG8w0D*CRb}XV=56_Z->c=EbsMRU2h}=tq
+IBH5wh8?uMD@No1v)`o@ew~Gn?CwXfG^XbO_|L?zU+x3uSp8xV>o)O?Rj!@oHh$;3pV~X{0ug>gk9H;XXI*FcGw{Xp@zqVx*cG@
4p&<!oFPdc&+XFWM_NE=rt);;_*t*FcnQ+R!wT0Xu6UH(Hf$4f4pSp()v+CR}`kmEk`JZ5*^Qzt06rrGwIMkVoClH%>^c){5!R4-
f`n){Wy59NPYPR{_~>C=H`i@Ppdn%R|&OIiO&O{jZ&=60Qxb5gg_@Bi*SVZm-Yk2TCK<p~OY6YL5{x__OV^sBOFZWYpfII~wTq<c
%t)d)s6&Wc&OjvrU2;*IKqa6@@<;6HA6JP~fTRk9M{KBtuQVQ{Z;#1!Aum|~+9l%tqzvbo1ARoAFcOgfu-OHoYLQRpUKC?;zhQT)
)SN*k>X{QK(6INc^2CsC<7rm2P7OKN64$hXs8#yNyB|JvPR8nuLe?TCHt%7C{05*Nw~X<bA7FhzU^07>PS`pmBySe)kd`z(Lm0I!
(3XT4n|_kt<^i{&$#I@2;Mib5S63j@~J&AWststTdp{mq3xL|5cNOW-#40XuQ^^(I^1E7ddZW%3vP)S+Gamqiu!T)ZEzsF*J7Kk8
^>+{0krE@c_~LgA8w;$=EtEK+dC@HeYU-Ok=-94?9xw(!kGBcyJvMJ{>tAape(p>hfQsoifYuHM)<0wUdPkjmQB{-YY{{sajz(!C
+1D)i<^q}yNTU0z!8toL;2^a<ha9=5;m%Ig>Q2zTNI9gc91A9;7<+|3BLyTuahIvta*03F5$<(Ieu^Fj`);~{>@X6QMo{G9WpKJU
7rnBc5K+L)y`?H_(p@veK7*?E0~^6@4AxS<RrD~aa03)TQhpZO9dm;O3WSMTy+IW>KzLp<+d`3B$aVMFS!ysoP$4A9{TbD+Gc@b1
Pt519xqqn2Brq!%$uZGxU2$s2s@o{K_Cf2UF9<tJ#-ACb1F-5yn3fGN_A$!!T>8`cBvHcTZ~!oSHaSRFo)mjt$IHUc%Vl&a+f2q|
KoU6U$^O0rl`RRpzg6}U?cA`*eOAb@hAqByp!USx?e7TXNt;S`=$b60YO4Zu7}bZr8?EVWa+4VTDC7}D*pf6m$`7z&VXNA5j{be}
O}+vZ?M_cH2a>+vQ467;Qng!{SZr~U6#wg<x92okgix0m1TQBaO>`|D!r-WLtaxffiiL^0`1yJB4w8s>^(a(?C-I~0?08I&{GIgf
ej8s=*Kw!QvMK$Ev5#rxOE3(l1_Etz^@uU>0I@i9<-HR2CTrqh<d4GllFDyPR_W8+}aGwx`D4g8!owXbTe!U%C+;O07ASQWbeGgE
^JK!V+%wsKOaOXO^P3l>HA>(k&q!9J)a?!j7po|+=qwhKF$2tJ45;4?&{Upa-
AdV_8}>lh1N*M0_`z=xqf@L->X9)>f*aqRI;6Cu6Wks`2&Tma(OPoOIm$&uo&lz~_b4}hB>hOpyE1h?r0(vAJD^*Q_u-_W|tsl6D
|J)Xto^#Cgfr284I9qBIPd=@TLBi#w02i!&DUJ3uf5$=IJ2Xd=s5k$Bh4NED6+eS3cj>*mvc))I#QRQUIn`Vt-@(Z7dw@ZiDqL^$
TpNmmUR@(F*#q<utgO|GwyPP%fKRo!ggyF%Zy#MCGGDs=EP``Knq?YMkYVH_ZgnzSkvD?{CRWU+yk(Kswn_Fuh-@B6O;v)DLU4^k
&0vtpXX#%L{1{W$9w`Fx>$71nt54fSzYOb(jl}rszgwOE-Kur&yi^!YCC-9}gm8!&~IG42;-URFEh0>058*kSz5v+j!z3j}S{`1=
O&UP;IEamj<m<XfD_fQQNfFvC0j^tEgu9T8Qy5s2lAl(y4iGa~vM0bt=#A1mcgN1NMajLLhWFvuaCxgup;htf<D`9Y#L0l4y{od(
|o#3IERH<hZ+l&$;ib;p6g^ywqpe=G?VsaiU<=LIr`t1t8ra|>R>6g!vxmB)?sJ?T*9?nGdJw0Pfi>bcX*KcF1oEml4n@}!&$jhX
p?WqIG<$gS>6Xo(~<A+oxmkFSN=7_DFqhM-ReZSMy;kyM%0M$t?=Ol*eq)BzYo~e`Pun!2Q<KvEP>Z<QMgh5vTkFih<4g<?bRD&L
dK5C{0C&Kr1enfQq&O%h*mDo#zlB~o~eXplui0ZptGl4YK_ZwO}y+y#>yXu?EyF;uX3Lw(GjC=->?mp@=4%0gcpq-jR<DP`g>Z<S
Otb8ubJsO029B||!+(g3}Go~+>!2Pzqe3jD(xX%W~B$Y+LAJu!!QB2sKpCF2fOXh|Ursr|iI{uRrH|<CD5$h0t7YAaBJDyX^5r4-
^*j9+Y+drLCn)v&P{Q$3FIpeZjC5WrcqGvRDXJ%F)u9|o0NIl{z_cxe=;i_fSQj6vEwj+^isYN^(rSh#ih=r6Q9<+ste8hvr1rt&
k9!vmJFbTHXFbhwi5Xa_oqlk@~G>AC1RzD6Pj$PP6G%(pIf&%atyh~-U5+LGldQCMn61h0y?>!(HApVY3&M=zzdlyvzb{qb|j{>C
IfqbW11a}LN?vt3K0qH(pZzEzNxQsg9wA2ECR(>KE;r?kKrONg=h#}mG{6^F}X%kYt{FrseUsqaD<TfnF>C;t!VzR%m@a+rx8Q~}
<d@}I@ib?F=@gtcvZH?nMHJbFGd|xw~Pww&dHrA*-g=jwc+Sb{G=99OEb(Cp7IYn=o=&1{$d-Fp1EWNh9y8#XDL;T`9x=wE|pI<f
W6SEfk>x$ewU7z*73TpbGb-wWJ2HzRsL+a2vpD>3{qILex!`Qt{c9uY2{)Pr|^*)=&0L>5t98K&s_j5usL|?$}L^H(x&n}rv@07t
{j8YyHpWywZ(0nqRa1lz3yVz(xvC?*^(0t-u8K5=IC%cU6>&4a6tQ&Pm_e|V}99}DFL%O3nH;_p8ht!oeObz<$-WNTwf7ZKFIW8O
FzG7__9p>ttiEtmOKR*-U#uVi;CW7u3*RfM{Olqm#5XD4bK1+`&y3;dplpmBQo1vJ@`gG2jnc2+M5*yjTB4gOY)jZi{!*SWa`Khu
S^rP8Q5I%o%tqeWN0=tLHXD#k}w8KBc!H+$I0H~x}-B0qr_lle$Mqv*%r}vWn|N9=M$fTF3;r-D46Te7~HQ}y{%+Y58kz=IXDL2r
2XnbnoF4NkHpxo(MTi1Xk5`HnF_nt%naB5&rV;I-bbLFW;^n2Qgr?^vxqW7|CJbNa09TJ=WAA7@N|0DN}ovC;9Ji0iEE)+q^5<Mf
w*gL^*P(gXkPzwzGMy+P-F*t*jE39$Xr1tmduB7*sdIl%+-U{n45~^YVNJ3xU)kltD-aAs^7?93V2yf5`hxdR5s<ecOSLU3^$t1*
qiv*T)Cg=9@D|X6@T3U|=`hF{>4qs}QNnna09;)kU(w!0QQg5A2s{ftcpWpaYll=!Go#np(C>gJYI{3Y54)Cr6U@&H<>>iv+K=}|
4@zgY_t$XAEZ(aP@J@>YTh<=r6k(}z=B0=kg$+=^^%iQy#wmN;F2Y;}CRbONe;jI0h&YFTLgmjb(p5}|AXIw~_h;W+X(x6(V#T0E
+%}@Z;bX%ghAf3pEGWQ3+0@C}-w>n{pReiw*M&|_gy;m^BoH!RXy^uB^v^;V)pYxsT9+*jxEt6>C+XmNff7LL;F!l3Yr|7c$&gCt
bIg-mvr+2#H_11yX#nurpJqUowcxa{GkV&vCC%u94Z7@U#<s%Fqf(N^#yEmF2YGdRkxNn+Hm%ngM8~_I`-K^Hk57g&#kUbP@<hxg
OFTa3vOmUJP6#seBZv}&ssfkQ|Ph)M#BI@X30G8;r6H!f|c%nQ+4rnYZ;%y!qKX&)$GOgMh#S>vcK0tZ4`Z4EK<%i(tvO{gQ?F^Q
r(Ac-Lc>^ZSqkZpJ%W@dq5?M99G`0%8cZOamxA#4v7Z}HxZ-#O7mevd}uaSRY<nD&e=A9P~m<RyN;iE&U<yDW!DkO(uhI}7vyMFs
)&RwT}LekxjTjqBnd#GMe-X(22BZ_$bcbZ0R4ROZb_%QYIpMH4L<A3{ssU;m0fk5jb`#JRQ?Ub)5R7<8j1WN6jPB%q=iJ)sfwDMm
P<-z2Gz_^Tiul;7pW;A}*bdrn@Jy+1<U+Dk#`_i=k$Z6Rp^!M81JkcNQ+#StuMvk%fy{+E*bW?iJYx=z`m&rI|kHN{ON4h|3@4Ab
$y#~o(jKRs|FO2(*U0afbtvp5l#1*8V{F&m?F5R9{#LJJhN!=P!O@{wOaWTd7Rl|WDk2$f`Q$MG>FK_V|oAQV9Fi-tH1pu<PUu~-
8^wO8k|DC^OTrGQ?`5thy1b|M`-O-dkl=t^3=jlHB=s?zvZh7f^)dR_y>IGAT2p@9>yY$bFE?XyUG)MMKb@uX|t$Pt~&%NY(yFYv
IMZcK*G5u#JI>E;j7MRmB07Ue*9rd57u8W;=3j)%id?`ItOdb9)(bRvaA6(QI{{`UpmWt*z^S^Wb4X7VXeUz=n6eA4%vtL!FyW6&
}lm2)A**AS}TWtLrM1KL`Uoy)D<-ydq2X+j$9bxz<B(^%b%wK%m($s&b-!J}KMf>h%^?S>av;KxaJ+f!w36HWd-T~<!6uYZ2#a|!
6eg-GQpU0Yll~l!hxQJdYq}-SHP5g;?=?0~s`v~(J-a{OHWlmxW;w2NGJ^1BOmKU|Vx<5T8fDM0rL^@48*jV=RowqLe-sZ7eL)6|
L{Qu@p5#WRGO&4L2Jpiw$1_`Pq6Yp-%khFR0nnvZv?*1J9(-}u{Cce%s@T$&>LJWc_J|_P2#KfOnJg=TYuNqJDF+WvWV#<sQ2<QI
;{$!I7
""".replace("\n", "")


def main():
    t0 = time.perf_counter()
    run_self_tests()
    t1 = time.perf_counter()
    lb_rat = certify_lb_dqg_2x2(CERT_B85)
    t2 = time.perf_counter()
    ub_rat, max_sr, max_hr = certify_ub_dmrg_krylov()
    t3 = time.perf_counter()
    check(lb_rat < ub_rat, "Certified interval inverted (lb >= ub)")
    lo_str = frac_floor_dec(lb_rat, digits=8)
    hi_str = frac_ceil_dec(ub_rat, digits=8)
    check(Fraction(lo_str) <= lb_rat and ub_rat <= Fraction(hi_str), "Outward decimal rounding failed")
    print(f"# self_tests={t1-t0:.2f}s lb_cert={t2-t1:.2f}s ub_cert={t3-t2:.2f}s total={t3-t0:.2f}s max_Sr={max_sr:.2e} max_Hr={max_hr:.2e}")
    print(json.dumps({"interval": [lo_str, hi_str]}))


if __name__ == "__main__":
    main()
