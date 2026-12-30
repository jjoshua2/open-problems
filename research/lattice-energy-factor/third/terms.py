"""Factors built from local energies: features X_k(x) of a configuration and all its neighbours, and a fit of exp(sum c_k X_k) on top of the second-order factor.
python terms.py table.npz cell"""
import sys, os, time, numpy as np, scipy.linalg as sl; here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here + "/../second"); import hosts, pair, second
def geometry(c):
    n = c.N; A = np.zeros((n, n), int); np.add.at(A, (c.bi, c.bj), 1); A = ((A + A.T) > 0).astype(int); P = [A.astype(bool)]; seen = A.astype(bool) | np.eye(n, dtype=bool)
    for _ in range(2): r = (P[-1].astype(int) @ A > 0) & ~seen; P.append(r); seen |= r
    # corner-sharing units: maximal cliques, found by growing each bond with its common neighbours
    G = {tuple(sorted({i, j} | {k for k in range(n) if A[i, k] and A[j, k]})) for i, j in zip(c.bi, c.bj)}; size = min(map(len, G)); G = [g for g in G if all(A[a, b] for a in g for b in g if a != b)]
    U = np.zeros((len(G), len(c.bi)), np.float32); 
    for k, g in enumerate(G): U[k] = np.isin(c.bi, g) & np.isin(c.bj, g)
    U /= np.maximum(U.sum(0), 1); V = np.zeros((n, len(c.bi)), np.float32); b = np.arange(len(c.bi)); np.add.at(V, (c.bi, b), 1); np.add.at(V, (c.bj, b), 1); return A, P, G, U, V
NAMES = "D1 D2 D3 unit2 unit3 unitpair site2 bond2 unitD".split()
def features(c, geo, X, H, clip):
    A, P, G, U, V = geo; nb = len(c.bi); S = len(X); out = np.empty((S, nb + 1, len(NAMES))); Y = np.repeat(X[:, None].astype(np.float32), nb + 1, 1); b = np.arange(nb); Y[:, b, c.bi], Y[:, b, c.bj] = X[:, c.bj], X[:, c.bi]
    UU = ((U > 0).astype(np.float32) @ (V > 0).T.astype(np.float32) > 0).astype(np.float32); UU = (UU @ UU.T > 0) & ~np.eye(len(G), dtype=bool); UU = UU.astype(np.float32)
    for k in range(3): out[..., k] = ((Y @ P[k].astype(np.float32)) * Y).sum(-1) / 8
    d = Y[..., c.bi] * Y[..., c.bj] / 4 * c.J.astype(np.float32); f = lambda z, q: q * np.tanh(z / q)
    e = f(d + H, clip); u = f((d + H) @ U.T, 2 * clip); v = f((d + H) @ V.T, 2 * clip); m = -.5 * 2; u0 = np.median(u); g = u - u0
    out[..., 3] = (g * g).sum(-1); out[..., 4] = (g**3).sum(-1); out[..., 5] = ((g @ UU) * g).sum(-1) / 2; w = v - np.median(v); out[..., 6] = (w * w).sum(-1); out[..., 7] = (e * e).sum(-1); out[..., 8] = (g * (d @ U.T)).sum(-1); return out
class Fit:
    def __init__(s, c, o, X, Z, tw, C):
        s.c, s.tw, s.C = c, np.array(tw, float), C; T = o.copy(); bad = (T[..., 1] > 1e14) | ~np.isfinite(T).all(-1); T[bad] = T[:, -1:].repeat(T.shape[1], 1)[bad]; T[..., 3][bad] = 0; s.T = T; a = 1 / (1 + (T[..., 1] / tw[2])**2 + ((T[..., 2] - tw[4]) / tw[7])**2); s.Z = (Z - np.median(Z[:, -1], 0)) * a[..., None]; s.sc = s.Z[:, -1].std(0); s.Z = s.Z / s.sc
        s.d = (np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * c.J / 4).sum(1); s.F0 = np.sqrt(second.F2(T[:, -1], *tw)**2 + tw[6]**2)
    def F(s, p):   # p: t, s, c_k
        z = s.tw.copy(); z[0], z[3] = p[0], p[1]; return second.F2(s.T, *z) * np.exp(np.clip(s.Z @ p[2:], -30, 30))
    def loc(s, f): return (s.d * f[:, -1] + (s.T[:, :-1, 3] * f[:, :-1]).sum(1)) / s.F0
    def value(s, p, sel, full=False):
        f = s.F(p); y = (f[:, -1] / s.F0).reshape(s.C, -1)[sel]; h = s.loc(f).reshape(s.C, -1)[sel]; w, e = (y * y).sum(1), (y * h).sum(1); n = len(w); E = e.sum() / w.sum() / s.c.N; J = (e.sum() - e) / (w.sum() - w) / s.c.N; return E, ((J - J.mean())**2).sum()**.5 * ((n - 1) / n)**.5, (y * y).sum()**2 / ((y**4).sum() * y.size), J
    def opt(s, free, sel, it=8, reg=.3):
        p = np.zeros(2 + s.Z.shape[-1]); p[0], p[1] = s.tw[0], s.tw[3]; st0 = np.concatenate([[.05, .01], np.full(s.Z.shape[-1], .05)]); best = (s.value(p, sel)[0], p.copy())
        rows = np.repeat(np.isin(np.arange(s.C), sel), len(s.d) // s.C)
        for _ in range(it):
            f = s.F(p); y = f[:, -1] / s.F0; Y, Hh = [y], [s.loc(f)]
            for k in free: q = p.copy(); q[k] += 1e-3 * st0[k]; g = (s.F(q) - f) / 1e-3; a = (g[rows, -1] / s.F0[rows] * y[rows]).sum() / (y[rows]**2).sum(); g = g - a * f; Y.append(g[:, -1] / s.F0); Hh.append(s.loc(g))
            B, H = np.stack(Y, 1)[rows], np.stack(Hh, 1)[rows]; S = B.T @ B; M = B.T @ H; M = (M + M.T) / 2; M[1:, 1:] += reg * np.diag(np.diag(S)[1:]); e, v = sl.eigh(M, S + 1e-6 * np.diag(np.diag(S))); d = v[1:, 0] / v[0, 0]; d *= min(1, 4 / np.abs(d).max())
            r = [(s.value(p2, sel), p2) for a in (1, .5, .25) for p2 in [p + a * np.bincount(free, d, len(p)) * st0]]; r = min(((v[0], q) for v, q in r if v[2] > .3), key=lambda z: z[0], default=None)
            if r is None or r[0] > best[0] - 1e-8: break
            best = (r[0], r[1].copy()); p = r[1]
        return best[1]
def cross(F, free, base):
    """gain over the refitted second-order factor, each half of the chains judged with numbers fitted on the other"""
    D, E = [], []; J = 0; a, b = np.arange(0, F.C, 2), np.arange(1, F.C, 2)
    for tr, te in ((a, b), (b, a)): p = F.opt(free, tr); q = F.opt(base, tr); v, w = F.value(p, te), F.value(q, te); d = v[3] - w[3]; n = len(d); D.append((v[0] - w[0], ((d - d.mean())**2).sum()**.5 * ((n - 1) / n)**.5, v[2])); E.append((v[0], w[0]))
    D = np.array(D); return D[:, 0].mean(), np.hypot(*D[:, 1]) / 2, D[:, 2].min(), np.mean(E, 0)
if __name__ == "__main__":
    z = np.load(sys.argv[1]); c, _, tw, _ = hosts.cell(sys.argv[2]); X, o, H, C = z["X"], z["o"], z["H"], int(z["C"]); geo = geometry(c); print(sys.argv[2], len(X), "units", len(geo[2]), "of", len(geo[2][0]), flush=True)
    for clip in (1.5, 4.):
        Z = np.concatenate([features(c, geo, X[k:k + 64], H[k:k + 64], clip) for k in range(0, len(X), 64)]); F = Fit(c, o, X, Z, tw, C); base = [0, 1]
        if clip == 1.5: print("start %.6f(%.6f)" % F.value(np.r_[tw[0], tw[3], np.zeros(len(NAMES))], np.arange(C))[:2])
        for s in [[k] for k in range(len(NAMES))] + [[0, 1, 2], [3, 5], [0, 1, 2, 3, 5, 6], list(range(len(NAMES)))]:
            if clip != 1.5 and s in ([0], [1], [2], [0, 1, 2]): continue
            g = cross(F, base + [2 + k for k in s], base); print("clip %.1f" % clip, "+".join(NAMES[k] for k in s), "gain %.0f(%.0f)e-6  share %.2f  E %.6f base %.6f" % (g[0] * 1e6, g[1] * 1e6, g[2], *g[3]), flush=True)
