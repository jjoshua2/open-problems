"""Marshall-signed projected pair state times a translation-symmetric spin Jastrow, and two exact Lanczos steps on it.
psi(x) = (-1)^{sum of up-site indices} det f(up, down) exp(J(x)),  J(x) = sum_{i<j} v[cls(i,j)] x_i x_j
Psi(x) = psi(x) (1 - t (E - m) + s (W - w + (E - m)^2)),  E = (H psi)/psi,  W = (H^2 psi)/psi - E^2.
Energies are totals in S.S units."""
import numpy as np, numba as nb, sys
sys.path.insert(0, "/workspace/x_heis_honeycomb98/repo/research/lattice-energy-factor")
import opt

def jclasses():
    L = 7; cells = [(x, y) for x in range(L) for y in range(L)]
    return opt.classes(cells, (L, L), 2, (1, 1), symmetric=True).astype(np.int64)

@nb.njit(cache=True)
def slogdet(f, x):
    N = x.shape[0]; n = N // 2
    up = np.empty(n, np.int64); dn = np.empty(n, np.int64); a = 0; b = 0; su = 0
    for i in range(N):
        if x[i] > 0:
            up[a] = i; a += 1; su += i
        else:
            dn[b] = i; b += 1
    D = np.empty((n, n))
    for r in range(n):
        for c in range(n):
            D[r, c] = f[up[r], dn[c]]
    sg = 1.0; lg = 0.0
    for c in range(n):
        p = c
        for r in range(c + 1, n):
            if abs(D[r, c]) > abs(D[p, c]): p = r
        if p != c:
            sg = -sg
            for k in range(n):
                tmp = D[p, k]; D[p, k] = D[c, k]; D[c, k] = tmp
        d = D[c, c]
        if d == 0.0:
            return 0.0, -1e300
        lg += np.log(abs(d))
        if d < 0: sg = -sg
        for r in range(c + 1, n):
            g = D[r, c] / d
            for k in range(c, n):
                D[r, k] -= g * D[c, k]
    if su % 2 == 1: sg = -sg
    return sg, lg

@nb.njit(cache=True)
def jast(x, cls, v):
    N = x.shape[0]; s = 0.0
    for i in range(N):
        for j in range(i + 1, N):
            s += v[cls[i, j]] * x[i] * x[j]
    return s

@nb.njit(cache=True)
def logpsi(f, x, cls, v):
    sg, lg = slogdet(f, x)
    return lg + jast(x, cls, v), sg

@nb.njit(cache=True)
def nbrs(f, x, cls, v, bi, bj):
    """-> diagonal energy, list of (bond, ratio psi(y)/psi(x)) for antiparallel bonds, and the flipped configs"""
    lp, sg = logpsi(f, x, cls, v)
    nb_ = bi.shape[0]
    idx = np.empty(nb_, np.int64); rat = np.empty(nb_); Y = np.empty((nb_, x.shape[0]), np.int8); k = 0; dg = 0.0
    for b in range(nb_):
        i = bi[b]; j = bj[b]
        if x[i] == x[j]:
            dg += 0.25
        else:
            dg -= 0.25
            y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
            l2, s2 = logpsi(f, y, cls, v)
            idx[k] = b; rat[k] = (s2 / sg) * np.exp(l2 - lp) if sg != 0 else 0.0
            for q in range(x.shape[0]): Y[k, q] = y[q]
            k += 1
    return dg, idx[:k], rat[:k], Y[:k]

@nb.njit(cache=True)
def eloc(f, x, cls, v, bi, bj):
    dg, idx, rat, Y = nbrs(f, x, cls, v, bi, bj)
    return dg + 0.5 * rat.sum()

@nb.njit(cache=True)
def EW(f, x, cls, v, bi, bj):
    """E_L and W of the host psi at x.  (H^2 psi)/psi = H_xx E + sum_y H_xy psi(y)/psi(x) E(y)"""
    dg, idx, rat, Y = nbrs(f, x, cls, v, bi, bj)
    E = dg + 0.5 * rat.sum()
    H2 = dg * E
    for k in range(len(idx)):
        H2 += 0.5 * rat[k] * eloc(f, Y[k], cls, v, bi, bj)
    return E, H2 - E * E

@nb.njit(cache=True)
def sweep(f, x, cls, v, bi, bj, tw, m, w, dressed):
    """one sweep of N proposals: exchange two random sites of opposite spin. tw = (t, s). returns acceptance"""
    N = x.shape[0]; acc = 0
    l0 = logamp(f, x, cls, v, bi, bj, tw, m, w, dressed)
    for q in range(N):
        i = np.random.randint(0, N); j = np.random.randint(0, N)
        if x[i] == x[j]: continue
        y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
        l1 = logamp(f, y, cls, v, bi, bj, tw, m, w, dressed)
        if np.log(np.random.random()) < 2 * (l1 - l0):
            x[:] = y; l0 = l1; acc += 1
    return acc / N

@nb.njit(cache=True)
def logamp(f, x, cls, v, bi, bj, tw, m, w, dressed):
    lp, sg = logpsi(f, x, cls, v)
    if not dressed: return lp
    E, W = EW(f, x, cls, v, bi, bj)
    u = E - m
    F = 1 - tw[0] * u + tw[1] * (W - w + u * u)
    return lp + np.log(abs(F) + 1e-300)

@nb.njit(cache=True)
def run_direct(f, X, cls, v, bi, bj, tw, m, w, burn, count, thin, seed):
    """sample the two-step state directly; returns local energies of Psi (chains, count)"""
    np.random.seed(seed)
    C = X.shape[0]; out = np.empty((C, count)); accs = np.zeros(C)
    for c in range(C):
        x = X[c].copy()
        for s in range(burn): sweep(f, x, cls, v, bi, bj, tw, m, w, True)
        for s in range(count):
            for q in range(thin): accs[c] += sweep(f, x, cls, v, bi, bj, tw, m, w, True)
            out[c, s] = eloc_psi(f, x, cls, v, bi, bj, tw, m, w)
            for q in range(x.shape[0]): X[c, q] = x[q]
    return out, accs / (count * thin)

@nb.njit(cache=True)
def eloc_psi(f, x, cls, v, bi, bj, tw, m, w):
    dg, idx, rat, Y = nbrs(f, x, cls, v, bi, bj)
    E, W = EW(f, x, cls, v, bi, bj); u = E - m
    F0 = 1 - tw[0] * u + tw[1] * (W - w + u * u)
    tot = dg
    for k in range(len(idx)):
        E2, W2 = EW(f, Y[k], cls, v, bi, bj); u2 = E2 - m
        F2 = 1 - tw[0] * u2 + tw[1] * (W2 - w + u2 * u2)
        tot += 0.5 * rat[k] * F2 / F0
    return tot

@nb.njit(cache=True)
def run_host(f, X, cls, v, bi, bj, burn, count, thin, seed):
    """sample the host psi; return E, W and configs"""
    np.random.seed(seed)
    C = X.shape[0]; E = np.empty((C, count)); W = np.empty((C, count)); XS = np.empty((C, count, X.shape[1]), np.int8)
    tw = np.zeros(2)
    for c in range(C):
        x = X[c].copy()
        for s in range(burn): sweep(f, x, cls, v, bi, bj, tw, 0.0, 0.0, False)
        for s in range(count):
            for q in range(thin): sweep(f, x, cls, v, bi, bj, tw, 0.0, 0.0, False)
            E[c, s], W[c, s] = EW(f, x, cls, v, bi, bj)
            for q in range(x.shape[0]): XS[c, s, q] = x[q]; X[c, q] = x[q]
    return E, W, XS
