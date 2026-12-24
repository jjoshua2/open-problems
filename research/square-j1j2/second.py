"""Second-order factor (pair.cpp, run2): near lists, sampling, and choosing t, s, q from stored tables."""
import numpy as np, pair
from numpy.ctypeslib import ndpointer as nd
import ctypes; I = ctypes.c_int; ip, dp = pair.ip, pair.dp; _l = pair._l
_l.run2.argtypes = [I, I, ip, ip, dp, dp, ip, ip, dp, I, ctypes.c_long, I, I, I, I, ip, dp, ip, dp]; _l.table2.argtypes = [I, I, ip, ip, dp, dp, ip, ip, I, ip, dp]
_l.energy_couplings.argtypes = [ctypes.c_void_p]; _l.dense_kernel.argtypes = [ctypes.c_void_p]
def _H(c):
    """couplings of the Hamiltonian: c.H if the factor's kernel c.J is another operator"""
    c._h = np.ascontiguousarray(getattr(c, 'H', c.J), float); _l.energy_couplings(c._h.ctypes.data); return c._h
def dense(c, lam=0., K=None):
    """from now on the factor is made of K = H + lam sum over all pairs of S_i.S_j (or of the matrix K); None: back to the bond list"""
    if lam is None: c._k = None; _l.dense_kernel(None); return
    if K is None: K = np.zeros((c.N, c.N)); np.add.at(K, (c.bi, c.bj), c.J); K = K + K.T + lam * (1 - np.eye(c.N))
    c._k = np.ascontiguousarray(K, float); _l.dense_kernel(c._k.ctypes.data)
def near(c, rc, slow=False):
    """bonds b' with a site at most rc steps (along bonds) from a site of b; rc < 0: all bonds"""
    n = len(c.bi)
    if rc < 0: m = np.ones((n, n), bool)
    else:
        A = np.eye(c.N, dtype=bool); a = A.copy(); a[c.bi, c.bj] = a[c.bj, c.bi] = True
        for _ in range(rc): A = (A.astype(np.float32) @ a.astype(np.float32)) > 0
        m = A[c.bi][:, c.bi] | A[c.bi][:, c.bj] | A[c.bj][:, c.bi] | A[c.bj][:, c.bj]
    if rc < 0 and not slow: p, i = near(c, 0); return np.concatenate([np.zeros(n, np.int32), [-1], p]).astype(np.int32), i      # the vectorised code for all pairs
    return np.concatenate([[0], np.cumsum(m.sum(1))]).astype(np.int32), np.nonzero(m)[1].astype(np.int32)
def run2(c, nr, x, tw, seed, burn, count, thin, every=1):
    x = np.array(x, np.int32); C = len(x); o = np.empty((C, count, 5)); tw = list(tw) + [0., 0., 1e9][len(tw) - 5:] if len(tw) < 8 else list(tw); xs = np.empty((C, count, c.N), np.int32); a = np.empty(C); _H(c); _l.run2(c.N, len(c.bi), c.bi, c.bj, c.J, c.f, *nr, np.array(tw, float), C, seed, burn, count, thin, every, x, o, xs, a); return x, o, a, xs
def table2(c, nr, X): X = np.ascontiguousarray(X, np.int32); o = np.empty((len(X), len(c.bi) + 1, 4)); _H(c); _l.table2(c.N, len(c.bi), c.bi, c.bj, c.J, c.f, *nr, len(X), X, o); return o
def F2(o, t, m, q, s, w, t1=0, c=0, k=1e9):
    """the factor, from the last axis E, R, W; non-finite entries (exact zeros of psi) are left out by the caller"""
    u = o[..., 0] - m; v = o[..., 2] - w; a = 1 / (1 + (o[..., 1] / q)**2 + (v / k)**2); s = s / (1 + 1e-10 * (o[..., 1] / q)**2); return np.exp(np.clip(a * (-t * u + s * v), -np.inf, 300)) * (1 + (1 - a) * (-t * u + s * (v + u * u)))
def logF(o, *tw): f = F2(o, *tw); return np.log(np.abs(f)), np.sign(f)
def energy(c, T, X, tw):
    """local energy of Psi and log F from the tables, X the configurations"""
    l, g = logF(T, *tw); d = np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * _H(c) / 4; return d.sum(1) + (T[:, :-1, 3] * np.exp(np.clip(l[:, :-1] - l[:, -1:], -50, 50)) * g[:, :-1] * g[:, -1:]).sum(1), l[:, -1]
def tune(c, T, X, tw0, chains, start=None, free=(0, 3), it=10, log=False, F0=None):
    """linear method for the numbers of the factor (0 t, 1 m, 2 log q, 3 s, 4 log k) from a table of samples of the state tw0.  -> tw, energy per site, error, effective fraction"""
    import scipy.linalg as sl
    T = T.copy(); bad = (T[..., 1] > 1e14) | ~np.isfinite(T).all(-1); T[bad] = T[:, -1:].repeat(T.shape[1], 1)[bad]; T[..., 3][bad] = 0; d = (np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * _H(c) / 4).sum(1); F0 = np.sqrt(F2(T[:, -1], *tw0)**2 + tw0[6]**2) if F0 is None else F0; S = len(X); n = S // chains
    def F(p): z = list(tw0); z[0], z[1], z[3] = p[0], p[1], p[3]; z[2] = np.exp(p[2]); z[7] = np.exp(p[4]); return F2(T, *z)
    loc = lambda f: (d * f[:, -1] + (T[:, :-1, 3] * f[:, :-1]).sum(1)) / F0; p = np.array([tw0[0], tw0[1], np.log(tw0[2]), tw0[3], np.log(tw0[7])], float) if start is None else np.array(start, float); step0 = np.array([.1, 5., .3, .02, .3])
    def value(p): f = F(p); y = f[:, -1] / F0; h = loc(f); w = (y * y).reshape(chains, -1).sum(1); e = (y * h).reshape(chains, -1).sum(1); return *pair.jack(lambda k: e[k].sum() / w[k].sum() / c.N, chains), w.sum()**2 / ((y**4).sum() * S)
    best = (value(p)[0], p.copy())
    for i in range(it):
        f = F(p); y = f[:, -1] / F0; D = [f]
        for k in free: q = p.copy(); e = step0[k] * 1e-3; q[k] += e; g = (F(q) - f) / e * step0[k]; D.append(g - f * ((g[:, -1] / F0 * y).sum() / (y * y).sum()))
        B = np.stack([g[:, -1] / F0 for g in D], 1); H = np.stack([loc(g) for g in D], 1); s = B.T @ B; h = B.T @ H; h = (h + h.T) / 2; h[1:, 1:] += np.diag(np.diag(s)[1:]) * 1.; e, v = sl.eigh(h, s + 1e-9 * np.diag(np.diag(s))); st = v[1:, 0] / v[0, 0]; st *= min(1, .7 / np.abs(st).max()); p[list(free)] += st * step0[list(free)]; r = value(p)
        if log: print("   ", i, np.round(p, 4), "%.6f(%.6f) eff %.3f" % r)
        if r[0] < best[0] and r[2] > .3: best = (r[0], p.copy())
    p = best[1]; z = list(tw0); z[0], z[1], z[2], z[3] = p[0], p[1], float(np.exp(p[2])), p[3]; z[7] = float(np.exp(p[4])); return z, *value(p)
