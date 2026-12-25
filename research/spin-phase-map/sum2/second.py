"""Factor and its tuning from stored tables; copied from research/lattice-energy-factor/second/second.py (commit 60ea2a54), without the sampling calls."""
import numpy as np, pair
def F2(o, t, m, q, s, w, t1=0, c=0, k=1e9):
    """the factor, from the last axis E, R, W; non-finite entries (exact zeros of psi) are left out by the caller"""
    u = o[..., 0] - m; v = o[..., 2] - w; a = 1 / (1 + (o[..., 1] / q)**2 + (v / k)**2); s = s / (1 + 1e-10 * (o[..., 1] / q)**2); return np.exp(np.clip(a * (-t * u + s * v), -np.inf, 300)) * (1 + (1 - a) * (-t * u + s * (v + u * u)))
def logF(o, *tw): f = F2(o, *tw); return np.log(np.abs(f)), np.sign(f)
def energy(c, T, X, tw):
    """local energy of Psi and log F from the tables, X the configurations"""
    l, g = logF(T, *tw); d = np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * c.J / 4; return d.sum(1) + (T[:, :-1, 3] * np.exp(np.clip(l[:, :-1] - l[:, -1:], -50, 50)) * g[:, :-1] * g[:, -1:]).sum(1), l[:, -1]
def tune(c, T, X, tw0, chains, start=None, free=(0, 3), it=10, log=False):
    """linear method for the numbers of the factor (0 t, 1 m, 2 log q, 3 s, 4 log k) from a table of samples of the state tw0.  -> tw, energy per site, error, effective fraction"""
    import scipy.linalg as sl
    T = T.copy(); bad = (T[..., 1] > 1e14) | ~np.isfinite(T).all(-1); T[bad] = T[:, -1:].repeat(T.shape[1], 1)[bad]; T[..., 3][bad] = 0; d = (np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * c.J / 4).sum(1); F0 = np.sqrt(F2(T[:, -1], *tw0)**2 + tw0[6]**2); S = len(X); n = S // chains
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
