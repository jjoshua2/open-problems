"""Which extra local quantity phi, entering as exp(a c (phi - mean)), lowers the energy most on top of the second-order factor?   python features.py cell host.npz scan_T.npz t,m,q,s,w,k [max samples]"""
import sys, ctypes, numpy as np, scipy.linalg as sl, pair, cells, second
name = sys.argv[1]; z = np.load(sys.argv[3]); n = int(sys.argv[5]) if len(sys.argv) > 5 else 10**9; C = 64; per = len(z["X"]) // C; use = min(per, n // C); I = np.arange(C * per).reshape(C, per)[:, :use].ravel(); X = np.ascontiguousarray(z["X"][I], np.int32); T = z["T"][I]; tw0 = list(z["tw"])
L, M, b, J = cells.cell(name); N = L * M; b = list(b); nb = len(b); b3 = [(x * M + y, (x + a) % L * M + (y + d) % M) for x in range(L) for y in range(M) for a, d in ((2, 0), (0, 2))]; ab = np.array(b + b3, np.int32); cl = np.repeat([0, 1, 2], 2 * N).astype(np.int32); f = np.ascontiguousarray(np.load(sys.argv[2])["f"]); c = pair.Cell(N, b, J, f)
g = ctypes.CDLL("./libfeat.so"); P = lambda a: a.ctypes.data_as(ctypes.c_void_p); p0, ix = second.near(c, 0); bi, bj = ab[:, 0].copy(), ab[:, 1].copy(); Q = np.empty((len(X), nb + 1, 14)); JJ = np.ascontiguousarray(J, float); g.table_f(N, nb, 3 * 2 * N, P(bi), P(bj), P(JJ), P(cl), P(f), P(p0), P(ix), len(X), P(X), P(Q))
t, m, q, s, w, k = map(float, sys.argv[4].split(",")); F0 = np.sqrt(second.F2(T[:, -1], *tw0)**2 + tw0[6]**2); F = second.F2(T, t, m, q, s, w, 0, 0, k); u, v = T[..., 0] - m, T[..., 2] - w; a = 1 / (1 + (T[..., 1] / q)**2 + (v / k)**2); d = (np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * J / 4).sum(1); med = np.median(Q[:, -1], 0); dead = T[..., 3:4] == 0; dead[:, -1] = False
Q = np.clip(Q - med, -1e6, 1e6); basis = [F] + [F * a * Q[..., i] for i in range(14)]; loc = lambda h: (d * h[:, -1] + (T[:, :-1, 3] * h[:, :-1]).sum(1)) / F0; B = np.stack([h[:, -1] / F0 for h in basis], 1); H = np.stack([loc(h) for h in basis], 1)
def solve(K, W=None): idx = [0] + [1 + i for i in K]; w = np.ones(len(B)) if W is None else W; S = (B[:, idx] * w[:, None]).T @ B[:, idx]; h = (B[:, idx] * w[:, None]).T @ H[:, idx]; h = (h + h.T) / 2; D = 1 / np.sqrt(np.diag(S)); e, U = sl.eigh(h * D * D[:, None], S * D * D[:, None] + 1e-8 * np.eye(len(idx))); return e[0] / N, U[:, 0] * D / (U[0, 0] * D[0])
def cv(K):      # fit on half of the chains, energy on the other half
    ch = np.repeat(np.arange(C), use); o = []
    for h in (0, 1):
        _, U = solve(K, (ch % 2 != h) * 1.); idx = [0] + [1 + i for i in K]; y, e = B[:, idx] @ U, H[:, idx] @ U; t0, e0 = B[:, 0], H[:, 0]; s = ch % 2 == h; o.append(((y * e)[s].sum() / (y * y)[s].sum() - (t0 * e0)[s].sum() / (t0 * t0)[s].sum()) / N)
    return np.mean(o), abs(o[0] - o[1]) / 2
nm = "E1 E2 W11 W12 W22 Wdiag R1 R2 zz1 zz2 zz3 E3 r3 |r|".split(); print("base", solve([])[0], len(X), "samples")
for i in range(14): print(f"{nm[i]:6s} fit {solve([i])[0]-solve([])[0]:+.6f}  held-out %+.6f (half-difference %.6f)" % cv([i]))
for K in ([0, 1], [2, 3, 4], [2, 3, 4, 5], [8, 9, 10], [6, 7, 12, 13], [0, 1, 2, 3, 4, 5, 8, 9, 10, 11], list(range(14))): print([nm[i] for i in K], f"fit {solve(K)[0]-solve([])[0]:+.6f}  held-out %+.6f (half-difference %.6f)" % cv(K))
