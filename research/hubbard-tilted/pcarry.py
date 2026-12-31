"""Carry a trained paired state to another cell of the same stripe period, also with antiperiodic edges: pcarry.py source_start.npz source_trained.npz target_start.npz out.npz [response scale k0]
Both starts come from the same one-body Hamiltonian and field (pstart.py). Training moved the pair function by F -> (1 + X) F (1 + X)^T + dF; X (short ranged, translation covariant) and dF are fitted on the source,
then moved to the target by displacement. Tables carry over as they are."""
import os, sys, numpy as np, scipy.sparse.linalg as sla, cbf, ppf, pairfit, meanfield as mf, hubbf as H
s0, _ = ppf.load(sys.argv[1]); s1, d1 = ppf.load(sys.argv[2]); t0, dt = ppf.load(sys.argv[3]); g, G = s0.geo, t0.geo; L, LG = g.L, G.L; assert g.lam == G.lam and g.ly % (2 * g.lam) == G.ly % (2 * g.lam) == 0
cls = cbf.classes(g); lab = cls["O"]; ok = lab >= 0; a, b = cls["rO"]; K = b - a; l0 = np.where(ok, lab - a, K); sg = cls["gO"]
def shapes(g): return [np.block([[np.zeros((g.L,) * 2), S], [-S, np.zeros((g.L,) * 2)]]) for S in (ppf.signed(q, g) for q in pairfit.shapes(g)[0])]
D, DG = shapes(g), shapes(G); nD = len(D); assert nD == len(DG) or print("shapes", nD, len(DG)); nD = min(nD, len(DG))
F0, F1 = s0.F, s1.F; x = np.zeros(K + nD); c = (F0 * F1).sum() / (F0 ** 2).sum(); mat = lambda x: np.append(x[:K], 0)[l0] * sg
# F1 = c [ (1+X)(F0 + dF)(1+X)^T ]; Gauss-Newton with a small ridge
def adj(M): return np.bincount(l0.ravel(), (M * sg).ravel(), K + 1)[:K]
for it in range(8):
    A = np.eye(2 * L) + mat(x); P = F0 + sum(x[K + i] * D[i] for i in range(nD)); M = A @ P; FF = M @ A.T; c = (FF * F1).sum() / (FF ** 2).sum(); R = F1 / c - FF
    def mv(y): Y = mat(y) @ (P @ A.T); q = A @ sum(y[K + i] * D[i] for i in range(nD)) @ A.T; return (Y - Y.T + q).ravel()
    def rmv(r): r = r.reshape(2 * L, -1); H = r @ (P @ A.T).T; H2 = -(r.T @ (P @ A.T).T); W = A.T @ r @ A; return np.concatenate([adj(H + H2), [(W * D[i]).sum() for i in range(nD)]])
    y = sla.lsqr(sla.LinearOperator((4 * L * L, K + nD), mv, rmv), R.ravel(), damp=float(np.linalg.norm(F0, 2)) * .03, iter_lim=300)[0]; x += y; print(it, "relative misfit", np.linalg.norm(R) / np.linalg.norm(F1 / c), "|X|", np.linalg.norm(mat(x)), flush=True)
print("pair shapes", np.round(x[K:], 5)); X = mat(x); X = X * np.tile(g.wrap, (2, 2)) if hasattr(g, "wrap") else X; per = 2, 2 * g.lam      # rows of X are covariant under x -> x + 2 and y -> y + 2 lam; the signs of an antiperiodic edge come back at the end
def step(a, n, m): d = (a[None] - a[:, None] + n // 2) % n - n // 2; h = m // 2; return d, np.where(abs(d) < h, 1.0, np.where(abs(d) == h, 1.0 if m == n else .5, 0.0))
if (G.lx, G.ly) in H.SKEW: dx, dy = H.offsets(G.lat); wx, wy = (np.where(2 * abs(d) < m, 1.0, np.where(2 * abs(d) == m, .5, 0.0)) for d, m in ((dx, g.lx), (dy, g.ly)))
else: (dx, wx), (dy, wy) = step(G.lat.x, G.lx, g.lx), step(G.lat.y, G.ly, g.ly)
site = lambda x, y: (x % g.lx) * g.ly + y % g.ly; bx, by = G.lat.x % per[0], G.lat.y % per[1]; i0 = site(bx, by); j0 = site(bx[:, None] + dx, by[:, None] + dy); XG = np.zeros((2 * LG,) * 2)
for p in (0, 1):
    for q in (0, 1): XG[p * LG:(p + 1) * LG, q * LG:(q + 1) * LG] = wx * wy * X[i0[:, None] + p * L, j0 + q * L]
X0 = XG
def pairfactors():
    """charge, spin and doublon-hole pair factors by displacement, without their tail beyond the old cell. Total charge and spin are fixed, so their tails are constants. The number P of empty and doubly
    occupied sites is not: its tail v0 P^2 / 2 acts as a field v0 <P> on every such site, which goes to the diagonal of v; copied to more sites it would change their number"""
    if (g.lx, g.ly) == (G.lx, G.ly): return {}
    hx, hy = g.lx // 2, g.ly // 2; ax, ay = abs(dx), abs(dy); edge = np.zeros((hx + 1, hy + 1), bool); edge[hx] |= G.L != g.L; edge[:, hy] |= G.ly != g.ly; out = {}; P = np.isin(d1["x"], (0, 3)).sum(1).mean()
    share = (ax <= hx) * (ay <= hy) * np.where((ax == hx) & (G.L > g.L), .5, 1.0) * np.where((ay == hy) & (G.ly > g.ly), .5, 1.0)
    for q in "wuv": m = getattr(s1.b, q)[0].reshape(g.lx, g.ly)[:hx + 1, :hy + 1]; tail = m[edge].mean(); out[q] = share * (m[np.minimum(ax, hx), np.minimum(ay, hy)] - tail) + (np.eye(LG) * 2 * tail * P if q == "v" else 0)
    print("doublon-hole tail", tail, "sites", P); return out
for a, c in ((2, 0), (0, 2 * g.lam)): r = site(g.lat.x + a, g.lat.y + c); r = np.concatenate([r, r + L]); assert np.allclose(X[np.ix_(r, r)], X), (a, c)
print("range of X:", [round(float(np.sqrt((X.reshape(2, L, 2, L) ** 2).sum((0, 2))[np.maximum(abs((g.lat.x[None] - g.lat.x[:, None] + g.lx // 2) % g.lx - g.lx // 2), abs((g.lat.y[None] - g.lat.y[:, None] + g.ly // 2) % g.ly - g.ly // 2)) == k].sum())), 4) for k in range(g.lx // 2 + 1)])
for cut in map(float, os.environ.get("RANGE", "inf").split(",")):      # RANGE, several allowed: Gaussian damping of the long-range part of X, which is mostly training noise and mixes close levels on long cells
    XG = ppf.signed(X0 * np.tile(np.exp(-(dx ** 2 + dy ** 2) / cut ** 2), (2, 2)), G); out = sys.argv[4] if cut == np.inf else sys.argv[4].replace(".npz", f"_{cut:g}.npz")
    A = np.eye(2 * LG) + XG; F = A @ (t0.F + sum(x[K + i] * DG[i] for i in range(nD))) @ A.T; F = (F - F.T) / 2; F /= abs(F).max(); tb, k = mf.tables(s1.b, G); k.update(pairfactors())
    B = cbf.State(G, t0.b.N, t0.b.Phi, tb, U=s1.U, t2=s1.b.t2, **k, **{z: getattr(s1.b, z) for z in ("f0", "fm", "hop", "kap", "ja")}); ex = {q: d1[q] for q in ("coef", "c0") if q in d1}; ppf.State(B, F).save(out, x=dt["x"], it=0, **ex)
    if G.L == g.L: print("self test: F", np.linalg.norm(F / np.linalg.norm(F) - F1 / np.linalg.norm(F1)))
