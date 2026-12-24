"""Metropolis sampling of |psi0|^2 (two determinants x charge/spin Jastrow), with local energies."""
import numpy as np, numba as nb
from numba import njit
from engine import occ_list, inverse, bsign, pc

@njit(cache=True)
def setup(M, m):
    occ = occ_list(m, 64); nf = len(occ)
    A = np.empty((nf, nf))
    for r in range(nf):
        for c in range(nf):
            A[r, c] = M[occ[r], c]
    Ainv = inverse(A)
    G = M @ Ainv          # G[s, p] = ratio when row p is replaced by site s (rows in current order)
    pos = np.full(64, -1, np.int64)
    for p in range(nf): pos[occ[p]] = p
    return Ainv, G, occ, pos

@njit(cache=True)
def jastrow_fields(up, dn, Vc, Vs):
    n = Vc.shape[0]
    nt = np.zeros(n); st = np.zeros(n)
    for i in range(n):
        a = int(np.int64((up >> np.uint64(i)) & np.uint64(1))); b = int(np.int64((dn >> np.uint64(i)) & np.uint64(1)))
        nt[i] = a + b; st[i] = a - b
    return Vc @ nt, Vs @ st

@njit(cache=True)
def djast(up, dn, spin, i, j, Vc, Vs, g, Wc, Ws):
    """change of log Jastrow when the spin-'spin' electron hops i -> j."""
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
def do_hop(M, Ainv, G, occ, pos, i, j):
    """apply hop i->j to inverse tables (row position kept)."""
    nf = len(occ); p = pos[i]
    r0 = G[j, p]
    col = Ainv[:, p].copy()
    row = G[j, :].copy()
    for q in range(nf):
        if q == p:
            for s in range(nf): Ainv[s, q] = col[s] / r0
        else:
            f = row[q] / r0
            for s in range(nf): Ainv[s, q] -= f * col[s]
    G[:, :] = M @ Ainv
    occ[p] = j; pos[i] = -1; pos[j] = p

@njit(cache=True)
def local_energy(up, dn, Gu, Gd, posu, posd, adj, adjn, U, g, Vc, Vs, Wc, Ws):
    n = Vc.shape[0]
    e = U * pc(up & dn)
    for spin in range(2):
        m = up if spin == 0 else dn
        G = Gu if spin == 0 else Gd
        pos = posu if spin == 0 else posd
        for i in range(n):
            if not ((m >> np.uint64(i)) & np.uint64(1)): continue
            for d in range(adjn[i]):
                j = adj[i, d]
                if (m >> np.uint64(j)) & np.uint64(1): continue
                r = G[j, pos[i]] * bsign(m, i, j)
                dj = djast(up, dn, spin, i, j, Vc, Vs, g, Wc, Ws)
                e += -bsign(m, i, j) * r * np.exp(dj)
    return e

@njit(cache=True)
def mc(up, dn, Mu, Md, adj, adjn, U, g, Vc, Vs, nburn, ns, thin, seed, p_any):
    np.random.seed(seed)
    n = Vc.shape[0]
    Au, Gu, occu, posu = setup(Mu, up); Ad, Gd, occd, posd = setup(Md, dn)
    nf = len(occu)
    Wc, Ws = jastrow_fields(up, dn, Vc, Vs)
    out_u = np.zeros(ns, np.uint64); out_d = np.zeros(ns, np.uint64); out_e = np.zeros(ns)
    acc = 0; prop = 0; k = 0
    for step in range(nburn + ns * thin):
        for _ in range(2 * nf):
            spin = np.random.randint(0, 2)
            q = np.random.randint(0, nf)
            if spin == 0:
                i = occu[q]; m = up
            else:
                i = occd[q]; m = dn
            if np.random.random() < p_any:
                j = np.random.randint(0, n)
            else:
                j = adj[i, np.random.randint(0, adjn[i])]
            if (m >> np.uint64(j)) & np.uint64(1): continue
            prop += 1
            if spin == 0: r = Gu[j, q]
            else: r = Gd[j, q]
            if abs(r) < 1e-300: continue
            dj = djast(up, dn, spin, i, j, Vc, Vs, g, Wc, Ws)
            lp = 2.0 * (np.log(abs(r)) + dj)
            if lp >= 0.0 or np.log(np.random.random()) < lp:
                acc += 1
                if spin == 0:
                    do_hop(Mu, Au, Gu, occu, posu, i, j)
                    up = up ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j))
                else:
                    do_hop(Md, Ad, Gd, occd, posd, i, j)
                    dn = dn ^ (np.uint64(1) << np.uint64(i)) ^ (np.uint64(1) << np.uint64(j))
                Wc, Ws = jastrow_fields(up, dn, Vc, Vs)
        if step >= nburn and (step - nburn) % thin == 0:
            out_u[k] = up; out_d[k] = dn
            out_e[k] = local_energy(up, dn, Gu, Gd, posu, posd, adj, adjn, U, g, Vc, Vs, Wc, Ws)
            k += 1
    return out_u, out_d, out_e, acc / max(prop, 1), up, dn

@njit(cache=True)
def logabs_psi(up, dn, Mu, Md, g, Vc, Vs):
    from engine import logpsi
    lp, s = logpsi(up, dn, Mu, Md, Vc, Vs, g)
    return lp
