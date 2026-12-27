"""Fast pair x spin-Jastrow host with E_L and W, using the block matrix M of pair.cpp (ratios of the Marshall-signed determinant)."""
import numpy as np, numba as nb

def build_M(f, x):
    """M as in pair.cpp set(): N x N, blocks. Returns M, log|det|, sign of det (bare)."""
    N = len(x); up = np.nonzero(x > 0)[0]; dn = np.nonzero(x < 0)[0]; n = len(up)
    slot = np.empty(N, np.int64); slot[up] = np.arange(n); slot[dn] = np.arange(n)
    D = f[up][:, dn].copy(); I = np.eye(n); lg = 0.0; sg = 1.0
    for c in range(n):
        p = c + np.argmax(np.abs(D[c:, c]))
        if p != c:
            sg = -sg; D[[p, c]] = D[[c, p]]; I[[p, c]] = I[[c, p]]
        d = D[c, c]; lg += np.log(abs(d)); sg *= np.sign(d); D[c] /= d; I[c] /= d
        g = D[:, c].copy(); g[c] = 0
        D -= np.outer(g, D[c]); I -= np.outer(g, I[c])
        D[:, c] = 0; D[c, c] = 1
    B = I  # B[b, a]
    G = f[up][:, up]
    Fq_dn = f[dn][:, dn]; Fq_up = f[dn][:, up]
    Xm = Fq_dn @ B            # X[s, c]
    V = Fq_up - Xm @ G        # Z
    Y = B @ G
    M = np.empty((N, N))
    for s in range(n):
        m0 = 2 * s; m1 = 2 * s + 1
        M[m0, 0::2] = Xm[s]; M[m0, 1::2] = V[s]
        M[m1, 0::2] = -B[s]; M[m1, 1::2] = Y[s]
    return M, slot, lg, sg

@nb.njit(cache=True)
def ratio_M(M, slot, spin, p, q):
    """pair ratio for exchanging sites p and q (opposite spins), Marshall-signed as in pair.cpp"""
    if spin[p] < 0:
        p, q = q, p
    m = M[2 * slot[q]:2 * slot[q] + 2, 2 * slot[p]:2 * slot[p] + 2]
    return -(m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0])

@nb.njit(cache=True)
def djast_exchange(x, cls, v, i, j):
    """J(y) - J(x) when opposite spins at i and j are exchanged (both flip)."""
    N = x.shape[0]; d = 0.0
    # x_i -> -x_i, x_j -> -x_j. term v_ab x_a x_b changes if exactly one of a,b is i or j
    for k in range(N):
        if k == i or k == j: continue
        d += v[cls[i, k]] * (-2.0 * x[i]) * x[k]
        d += v[cls[j, k]] * (-2.0 * x[j]) * x[k]
    # pair (i,j): both flip, product unchanged
    return d

@nb.njit(cache=True)
def jast(x, cls, v):
    N = x.shape[0]; s = 0.0
    for i in range(N):
        for j in range(i + 1, N):
            s += v[cls[i, j]] * x[i] * x[j]
    return s

@nb.njit(cache=True)
def el_from_M(M, slot, x, bi, bj, cls, v):
    N = x.shape[0]; E = 0.0
    for b in range(bi.shape[0]):
        i = bi[b]; j = bj[b]
        if x[i] == x[j]:
            E += 0.25
        else:
            r = ratio_M(M, slot, x, i, j) * np.exp(djast_exchange(x, cls, v, i, j))
            E += -0.25 + 0.5 * r
    return E

@nb.njit(cache=True)
def neigh_ratios(M, slot, x, bi, bj, cls, v):
    nb_ = bi.shape[0]
    idx = np.empty(nb_, np.int64); rat = np.empty(nb_); k = 0; dg = 0.0
    for b in range(nb_):
        i = bi[b]; j = bj[b]
        if x[i] == x[j]:
            dg += 0.25
        else:
            dg -= 0.25
            idx[k] = b; rat[k] = ratio_M(M, slot, x, i, j) * np.exp(djast_exchange(x, cls, v, i, j)); k += 1
    return dg, idx[:k], rat[:k]
