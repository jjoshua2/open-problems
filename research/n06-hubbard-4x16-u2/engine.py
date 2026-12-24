"""Numba engine: host amplitude (two Slater determinants x charge/spin Jastrow), BFS over configurations
within 3 hops storing psi(y)/psi(x), then Krylov vectors b_k(y) = (H^k psi)(y)/psi(x) for the Lanczos Ritz problem."""
import numpy as np, numba as nb
from numba import njit

@njit(cache=True)
def pc(m):
    c = 0
    mm = np.uint64(m)
    while mm:
        mm = mm & (mm - np.uint64(1)); c += 1
    return c

@njit(cache=True)
def bsign(m, i, j):
    lo = min(i, j); hi = max(i, j)
    inner = m & (((np.uint64(1) << np.uint64(hi)) - np.uint64(1)) ^ ((np.uint64(1) << np.uint64(lo + 1)) - np.uint64(1)))
    return -1.0 if pc(inner) & 1 else 1.0

@njit(cache=True)
def occ_list(m, n):
    out = np.empty(n, np.int64); k = 0
    for i in range(64):
        if (m >> np.uint64(i)) & np.uint64(1):
            out[k] = i; k += 1
    return out[:k]

@njit(cache=True)
def logdet_sorted(M, occ):
    nf = len(occ); A = np.empty((nf, nf))
    for r in range(nf):
        for c in range(nf):
            A[r, c] = M[occ[r], c]
    # LU with partial pivoting
    sign = 1.0; ld = 0.0
    for k in range(nf):
        p = k; mx = abs(A[k, k])
        for r in range(k + 1, nf):
            if abs(A[r, k]) > mx: mx = abs(A[r, k]); p = r
        if mx == 0.0: return -np.inf, 0.0
        if p != k:
            for c in range(nf):
                t = A[k, c]; A[k, c] = A[p, c]; A[p, c] = t
            sign = -sign
        ld += np.log(abs(A[k, k]))
        if A[k, k] < 0: sign = -sign
        for r in range(k + 1, nf):
            f = A[r, k] / A[k, k]
            for c in range(k + 1, nf):
                A[r, c] -= f * A[k, c]
    return ld, sign

@njit(cache=True)
def jastrow(up, dn, Vc, Vs, g):
    s = g * pc(up & dn)
    for i in range(Vc.shape[0]):
        ni = ((up >> np.uint64(i)) & np.uint64(1)) + ((dn >> np.uint64(i)) & np.uint64(1))
        si = int(np.int64((up >> np.uint64(i)) & np.uint64(1))) - int(np.int64((dn >> np.uint64(i)) & np.uint64(1)))
        if ni == 0 and si == 0: continue
        for j in range(i + 1, Vc.shape[0]):
            nj = ((up >> np.uint64(j)) & np.uint64(1)) + ((dn >> np.uint64(j)) & np.uint64(1))
            sj = int(np.int64((up >> np.uint64(j)) & np.uint64(1))) - int(np.int64((dn >> np.uint64(j)) & np.uint64(1)))
            s += Vc[i, j] * ni * nj + Vs[i, j] * si * sj
    return s

@njit(cache=True)
def logpsi(up, dn, Mu, Md, Vc, Vs, g):
    lu, su = logdet_sorted(Mu, occ_list(up, Vc.shape[0]))
    ld, sd = logdet_sorted(Md, occ_list(dn, Vc.shape[0]))
    return lu + ld + jastrow(up, dn, Vc, Vs, g), su * sd

@njit(cache=True)
def inverse(A):
    n = A.shape[0]; M = A.copy(); I = np.eye(n)
    for k in range(n):
        p = k
        for r in range(k + 1, n):
            if abs(M[r, k]) > abs(M[p, k]): p = r
        if p != k:
            for c in range(n):
                t = M[k, c]; M[k, c] = M[p, c]; M[p, c] = t
                t = I[k, c]; I[k, c] = I[p, c]; I[p, c] = t
        piv = M[k, k]
        for c in range(n):
            M[k, c] /= piv; I[k, c] /= piv
        for r in range(n):
            if r != k:
                f = M[r, k]
                if f != 0.0:
                    for c in range(n):
                        M[r, c] -= f * M[k, c]; I[r, c] -= f * I[k, c]
    return I

@njit(cache=True)
def occ_inverse(M, m):
    occ = occ_list(m, 64); nf = len(occ); A = np.empty((nf, nf))
    for r in range(nf):
        for c in range(nf):
            A[r, c] = M[occ[r], c]
    return inverse(A), occ

@njit(cache=True)
def ratio_hop(M, Ainv, occ, m, i, j):
    """psi_det ratio for moving the electron i -> j, with sorted rows. Returns ratio (incl. fermion ordering)."""
    nf = len(occ); p = 0
    for r in range(nf):
        if occ[r] == i: p = r
    # determinant ratio replacing row p by row j of M
    r0 = 0.0
    for c in range(nf):
        r0 += M[j, c] * Ainv[c, p]
    return r0 * bsign(m, i, j)

@njit(cache=True)
def update_inverse(M, Ainv, occ, i, j):
    """new inverse after replacing occupied site i by j (rows kept in position; ordering sign handled separately)."""
    nf = len(occ); p = 0
    for r in range(nf):
        if occ[r] == i: p = r
    r0 = 0.0
    for c in range(nf):
        r0 += M[j, c] * Ainv[c, p]
    # Sherman-Morrison: A' = A + e_p (rowj - rowi)^T ; rowdiff . Ainv[:,p] = r0 - 1
    u = np.empty(nf)   # Ainv @ e_p = column p
    w = np.empty(nf)   # rowdiff @ Ainv
    for a in range(nf):
        u[a] = Ainv[a, p]
    for b in range(nf):
        s = 0.0
        for c in range(nf):
            s += (M[j, c] - M[i, c]) * Ainv[c, b]
        w[b] = s
    new = np.empty((nf, nf))
    for a in range(nf):
        for b in range(nf):
            new[a, b] = Ainv[a, b] - u[a] * w[b] / r0
    nocc = occ.copy(); nocc[p] = j; nocc.sort()
    return new, nocc

@njit(cache=True)
def key_of(up, dn):
    return (np.int64(up) * np.int64(0)) , 0  # placeholder, replaced by python dict

# ---------- hash table (open addressing) on pairs of uint64 ----------
@njit(cache=True)
def hmix(a, b):
    x = a * np.uint64(0x9E3779B97F4A7C15) + b * np.uint64(0xC2B2AE3D27D4EB4F)
    x ^= x >> np.uint64(29); x *= np.uint64(0xBF58476D1CE4E5B9); x ^= x >> np.uint64(32)
    return x

@njit(cache=True)
def ht_find(ku, kd, used, tu, td, mask, up, dn):
    h = int(np.int64(hmix(up, dn) & mask))
    while used[h]:
        if tu[h] == up and td[h] == dn: return ku[h]  # stored index
        h = int(np.int64(np.uint64(h + 1) & mask))
    return -1

@njit(cache=True)
def ht_insert(ku, used, tu, td, mask, up, dn, idx):
    h = int(np.int64(hmix(up, dn) & mask))
    while used[h]:
        h = int(np.int64(np.uint64(h + 1) & mask))
    used[h] = True; tu[h] = up; td[h] = dn; ku[h] = idx

@njit(cache=True)
def bfs(up0, dn0, adj, adjn, Mu, Md, Vc, Vs, g, maxconf):
    """returns arrays of configs and a(y) = psi(y)/psi(x0) for all configs within 3 hops, plus layer ids."""
    cap = 1
    while cap < 4 * maxconf: cap *= 2
    tu = np.zeros(cap, np.uint64); td = np.zeros(cap, np.uint64); used = np.zeros(cap, np.bool_); ku = np.zeros(cap, np.int64)
    mask = np.uint64(cap - 1)
    CU = np.zeros(maxconf, np.uint64); CD = np.zeros(maxconf, np.uint64); A = np.zeros(maxconf); LAY = np.zeros(maxconf, np.int64)
    lp0, sp0 = logpsi(up0, dn0, Mu, Md, Vc, Vs, g)
    n = 1; CU[0] = up0; CD[0] = dn0; A[0] = 1.0; LAY[0] = 0
    ht_insert(ku, used, tu, td, mask, up0, dn0, 0)
    # inverses stored for configs in layers <= 2
    nf = pc(up0)
    start = 0
    for layer in range(3):
        end = n
        for c in range(start, end):
            up = CU[c]; dn = CD[c]
            for spin in range(2):
                m = up if spin == 0 else dn
                occ = occ_list(m, 64)
                for i in occ:
                    for d in range(adjn[i]):
                        j = adj[i, d]
                        if (m >> np.uint64(j)) & np.uint64(1): continue
                        if spin == 0:
                            nu = up ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j)); nd = dn
                        else:
                            nu = up; nd = dn ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j))
                        if ht_find(ku, ku, used, tu, td, mask, nu, nd) >= 0: continue
                        lp, sp = logpsi(nu, nd, Mu, Md, Vc, Vs, g)
                        a = sp * sp0 * np.exp(lp - lp0) if lp > -np.inf else 0.0
                        CU[n] = nu; CD[n] = nd; A[n] = a; LAY[n] = layer + 1
                        ht_insert(ku, used, tu, td, mask, nu, nd, n)
                        n += 1
                        if n >= maxconf: return CU[:n], CD[:n], A[:n], LAY[:n], tu, td, used, ku, mask, -1
        start = end
    return CU[:n], CD[:n], A[:n], LAY[:n], tu, td, used, ku, mask, 0

@njit(cache=True)
def apply_H(CU, CD, A, LAY, tu, td, used, ku, mask, adj, adjn, U, maxlayer, out):
    """out[c] = (H a)(c) for configs with LAY <= maxlayer."""
    for c in range(len(CU)):
        if LAY[c] > maxlayer: continue
        up = CU[c]; dn = CD[c]
        s = U * pc(up & dn) * A[c]
        for spin in range(2):
            m = up if spin == 0 else dn
            occ = occ_list(m, 64)
            for i in occ:
                for d in range(adjn[i]):
                    j = adj[i, d]
                    if (m >> np.uint64(j)) & np.uint64(1): continue
                    if spin == 0:
                        nu = up ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j)); nd = dn
                    else:
                        nu = up; nd = dn ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j))
                    k = ht_find(ku, ku, used, tu, td, mask, nu, nd)
                    s += -bsign(m, i, j) * A[k]
        out[c] = s

@njit(cache=True)
def krylov(up0, dn0, adj, adjn, Mu, Md, Vc, Vs, g, U, maxconf):
    CU, CD, A, LAY, tu, td, used, ku, mask, err = bfs_inc(up0, dn0, adj, adjn, Mu, Md, Vc, Vs, g, maxconf)
    if err < 0: return np.zeros(6), len(CU), -1
    n = len(CU)
    b1 = np.zeros(n); b2 = np.zeros(n); b3 = np.zeros(n)
    apply_H(CU, CD, A, LAY, tu, td, used, ku, mask, adj, adjn, U, 2, b1)
    apply_H(CU, CD, b1, LAY, tu, td, used, ku, mask, adj, adjn, U, 1, b2)
    apply_H(CU, CD, b2, LAY, tu, td, used, ku, mask, adj, adjn, U, 0, b3)
    # sanity: b1 at centre equals local energy
    return np.array([1.0, b1[0], b2[0], b3[0], b2[0] * b2[0], b2[0] * b3[0]]), n, 0
@njit(cache=True)
def sorted_inverse_G(M, m):
    occ = occ_list(m, M.shape[0]); nf = len(occ)
    A = np.empty((nf, nf))
    for r in range(nf):
        for c in range(nf):
            A[r, c] = M[occ[r], c]
    Ainv = inverse(A)
    pos = np.full(M.shape[0], -1, np.int64)
    for p in range(nf): pos[occ[p]] = p
    return Ainv, occ, pos

@njit(cache=True)
def hop_ratio_and_update(M, Ainv, occ, pos, m, i, j):
    """returns (det ratio including ordering sign, new Ainv, new occ, new pos) for moving i->j, rows kept sorted."""
    nf = len(occ); p = pos[i]
    r0 = 0.0
    for c in range(nf):
        r0 += M[j, c] * Ainv[c, p]
    # new position q of j among the remaining occupied sites
    q = 0
    for r in range(nf):
        if r != p and occ[r] < j: q += 1
    fs = 1.0 if (abs(q - p) % 2 == 0) else -1.0
    if abs(r0) < 1e-12:
        # near node: Sherman-Morrison would divide by ~0 (ZeroDivisionError when exactly 0).
        # direct fallback: build the new sorted occupation, ratio from log-dets, inverse by Gauss-Jordan.
        nocc_d = np.empty(nf, np.int64)
        for rr in range(nf):
            nocc_d[rr] = j if rr == p else occ[rr]
        nocc_d.sort()
        l0, s0 = logdet_sorted(M, occ)
        l1, s1 = logdet_sorted(M, nocc_d)
        if l1 == -np.inf or l0 == -np.inf:
            rd = 0.0
        else:
            rd = s1 * s0 * np.exp(l1 - l0)
        if rd != 0.0 and abs(rd) < 1e-10:
            rd = 0.0  # numerically singular new determinant: treat as a node, do not invert
        new_d = np.zeros((nf, nf))
        npos_d = pos.copy()
        if rd != 0.0:
            A_d = np.empty((nf, nf))
            for a in range(nf):
                for b in range(nf):
                    A_d[a, b] = M[nocc_d[a], b]
            new_d = inverse(A_d)
            npos_d[i] = -1
            for rr in range(nf):
                npos_d[nocc_d[rr]] = rr
        return rd, new_d, nocc_d, npos_d
    # Sherman-Morrison on inverse (row p replaced by row j of M)
    col = Ainv[:, p].copy()
    w = np.zeros(nf)
    for b in range(nf):
        s = 0.0
        for c in range(nf):
            s += (M[j, c] - M[i, c]) * Ainv[c, b]
        w[b] = s
    B = np.empty((nf, nf))
    for a in range(nf):
        for b in range(nf):
            B[a, b] = Ainv[a, b] - col[a] * w[b] / r0
    # rows of B' = P B: row p moved to q. inverse: B'^{-1} = B^{-1} P^{-1}: permute columns.
    new = np.empty((nf, nf))
    # build new column order
    order = np.empty(nf, np.int64)
    # old rows sequence with p removed, j inserted at q
    tmp = np.empty(nf - 1, np.int64); k = 0
    for r in range(nf):
        if r != p: tmp[k] = r; k += 1
    k = 0
    for r in range(nf):
        if r == q: order[r] = p
        else:
            order[r] = tmp[k]; k += 1
    # B' [r, :] = B[order[r], :], so B'^{-1}[:, r] = B^{-1}[:, order[r]]
    for r in range(nf):
        for a in range(nf):
            new[a, r] = B[a, order[r]]
    nocc = np.empty(nf, np.int64)
    for r in range(nf):
        nocc[r] = j if order[r] == p else occ[order[r]]
    npos = pos.copy(); npos[i] = -1
    for r in range(nf):
        npos[nocc[r]] = r
    return r0 * fs, new, nocc, npos

rng = np.random.default_rng(0)
n = 12; nf = 4
M = rng.normal(size=(n, nf))
for trial in range(200):
    sites = rng.permutation(n)
    occs = sorted(sites[:nf]); m = sum(1 << int(s) for s in occs)
    Ainv, occ, pos = sorted_inverse_G(M, np.uint64(m))
    i = int(rng.choice(occs)); j = int(rng.choice([s for s in range(n) if s not in occs]))
    r, new, nocc, npos = hop_ratio_and_update(M, Ainv, occ, pos, np.uint64(m), i, j)
    m2 = m ^ (1 << i) ^ (1 << j)
    l0, s0 = logdet_sorted(M, occ_list(np.uint64(m), n)); l1, s1 = logdet_sorted(M, occ_list(np.uint64(m2), n))
    ref = s0 * s1 * np.exp(l1 - l0)
    A2, o2, p2 = sorted_inverse_G(M, np.uint64(m2))
    assert abs(r - ref) < 1e-9 * max(1, abs(ref)), (r, ref)
    assert np.abs(new - A2).max() < 1e-8, np.abs(new - A2).max()
    assert (nocc == o2).all(), (nocc, o2, occ, i, j)
    assert (npos == p2).all()


@njit(cache=True)
def fields_of(up, dn, Vc, Vs):
    n = Vc.shape[0]
    nt = np.zeros(n); st = np.zeros(n)
    for i in range(n):
        a = int(np.int64((up >> np.uint64(i)) & np.uint64(1))); b = int(np.int64((dn >> np.uint64(i)) & np.uint64(1)))
        nt[i] = a + b; st[i] = a - b
    return Vc @ nt, Vs @ st

@njit(cache=True)
def djast2(up, dn, spin, i, j, Vc, Vs, g, Wc, Ws):
    other = dn if spin == 0 else up
    oi = int(np.int64((other >> np.uint64(i)) & np.uint64(1))); oj = int(np.int64((other >> np.uint64(j)) & np.uint64(1)))
    d = g * (oj - oi)
    d += (Wc[j] - Wc[i]) + 0.5 * (Vc[i, i] + Vc[j, j]) - Vc[i, j]
    if spin == 0:
        d += (Ws[j] - Ws[i]) + 0.5 * (Vs[i, i] + Vs[j, j]) - Vs[i, j]
    else:
        d += (Ws[i] - Ws[j]) + 0.5 * (Vs[i, i] + Vs[j, j]) - Vs[i, j]
    return d


@njit(cache=True)
def rel_amp_scratch(up, dn, up0, dn0, Mu, Md, Vc, Vs, g):
    lp, sp = logpsi(up, dn, Mu, Md, Vc, Vs, g)
    lp0, sp0 = logpsi(up0, dn0, Mu, Md, Vc, Vs, g)
    if lp == -np.inf: return 0.0
    return sp * sp0 * np.exp(lp - lp0)

@njit(cache=True)
def bfs_inc(up0, dn0, adj, adjn, Mu, Md, Vc, Vs, g, maxconf):
    cap = 1
    while cap < 4 * maxconf: cap *= 2
    tu = np.zeros(cap, np.uint64); td = np.zeros(cap, np.uint64); used = np.zeros(cap, np.bool_); ku = np.zeros(cap, np.int64)
    mask = np.uint64(cap - 1)
    CU = np.zeros(maxconf, np.uint64); CD = np.zeros(maxconf, np.uint64); A = np.zeros(maxconf); LAY = np.zeros(maxconf, np.int64)
    n = 1; CU[0] = up0; CD[0] = dn0; A[0] = 1.0; LAY[0] = 0
    ht_insert(ku, used, tu, td, mask, up0, dn0, 0)
    nf = pc(up0)
    STORE = 60000
    nsite = Mu.shape[0]
    IU = np.zeros((STORE, nf, nf)); ID = np.zeros((STORE, nf, nf))
    OU = np.zeros((STORE, nf), np.int64); OD = np.zeros((STORE, nf), np.int64)
    PU = np.zeros((STORE, nsite), np.int64); PD = np.zeros((STORE, nsite), np.int64)
    WC = np.zeros((STORE, nsite)); WS = np.zeros((STORE, nsite))
    OK = np.zeros(STORE, np.bool_)
    iu, ou_, pu_ = sorted_inverse_G(Mu, up0); idn, od_, pd_ = sorted_inverse_G(Md, dn0)
    IU[0] = iu; ID[0] = idn; OU[0] = ou_; OD[0] = od_; PU[0] = pu_; PD[0] = pd_
    wc, ws = fields_of(up0, dn0, Vc, Vs); WC[0] = wc; WS[0] = ws
    OK[0] = True
    start = 0
    for layer in range(3):
        end = n
        for c in range(start, end):
            up = CU[c]; dn = CD[c]
            if c < STORE and not OK[c]:
                if abs(A[c]) > 1e-10:  # skip (near-)nodes: their determinants are singular and the inverse would divide by 0
                    iu, ou_, pu_ = sorted_inverse_G(Mu, up); idn, od_, pd_ = sorted_inverse_G(Md, dn)
                    IU[c] = iu; OU[c] = ou_; PU[c] = pu_; ID[c] = idn; OD[c] = od_; PD[c] = pd_
                    wc, ws = fields_of(up, dn, Vc, Vs); WC[c] = wc; WS[c] = ws
                    OK[c] = True
            usable = c < STORE and OK[c]
            for spin in range(2):
                m = up if spin == 0 else dn
                if usable:
                    occ = OU[c] if spin == 0 else OD[c]
                else:
                    occ = occ_list(m, nsite)
                for p in range(nf):
                    i = occ[p]
                    for d in range(adjn[i]):
                        j = adj[i, d]
                        if (m >> np.uint64(j)) & np.uint64(1): continue
                        if spin == 0:
                            nu = up ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j)); nd = dn
                        else:
                            nu = up; nd = dn ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j))
                        if ht_find(ku, ku, used, tu, td, mask, nu, nd) >= 0: continue
                        r = 0.0; good = False
                        if usable:
                            if spin == 0:
                                r, newI, nocc, npos = hop_ratio_and_update(Mu, IU[c], OU[c], PU[c], m, i, j)
                            else:
                                r, newI, nocc, npos = hop_ratio_and_update(Md, ID[c], OD[c], PD[c], m, i, j)
                            good = abs(r) > 1e-10
                        if good:
                            dj = djast2(up, dn, spin, i, j, Vc, Vs, g, WC[c], WS[c])
                            A[n] = A[c] * r * np.exp(dj)
                        else:
                            A[n] = rel_amp_scratch(nu, nd, up0, dn0, Mu, Md, Vc, Vs, g)
                        CU[n] = nu; CD[n] = nd; LAY[n] = layer + 1
                        ht_insert(ku, used, tu, td, mask, nu, nd, n)
                        if layer + 1 <= 2:
                            if n >= STORE: return CU[:n], CD[:n], A[:n], LAY[:n], tu, td, used, ku, mask, -1
                            if good:
                                if spin == 0:
                                    IU[n] = newI; OU[n] = nocc; PU[n] = npos; ID[n] = ID[c]; OD[n] = OD[c]; PD[n] = PD[c]
                                else:
                                    ID[n] = newI; OD[n] = nocc; PD[n] = npos; IU[n] = IU[c]; OU[n] = OU[c]; PU[n] = PU[c]
                                wc, ws = fields_of(nu, nd, Vc, Vs); WC[n] = wc; WS[n] = ws
                                OK[n] = True
                            else:
                                OK[n] = False
                        n += 1
                        if n >= maxconf: return CU[:n], CD[:n], A[:n], LAY[:n], tu, td, used, ku, mask, -1
        start = end
    return CU[:n], CD[:n], A[:n], LAY[:n], tu, td, used, ku, mask, 0
