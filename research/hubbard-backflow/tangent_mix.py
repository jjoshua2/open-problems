"""tangent.py for one-determinant (x-y plane) states: held-out R^2 of the local energy on candidate extensions."""
import sys, time, numpy as np, scipy.linalg as sl, hubbf as H, pbf, multiprocessing as mp
st, d = pbf.load(sys.argv[1]); per = int(sys.argv[2]); g = st.geo; L = g.L; lat = g.lat; nn = g.nn; nc = 128; x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 9); st.run(x, r, seeded=False, burn=20, single=True, eloc=False)
oc, oe, ol, info = st.run(x, r, ns=per, thin=4); conf = oc.transpose(1, 0, 2).reshape(-1, L).copy(); e = oe.T.reshape(-1); n = len(e); fold = (np.arange(n) // per) % 2; print("E", e.mean() / L, "var/L", e.var() / L, "n", n); H.lib.set_threads(1)
cls, sc = pbf.tie(g, gate=True, tieH="stripe", tieT="stripe", orbr=6); O = st.evaluate(conf, cls, sc, eloc=False)[3]; F = {q: O[:, a:b] for q, (a, b) in cls["ranges"].items()}; H.lib.set_threads(1)
dx = np.abs(lat.x[:, None] - lat.x[None]); dx = np.minimum(dx, g.lx - dx); dy = np.abs(lat.y[:, None] - lat.y[None]); dy = np.minimum(dy, g.ly - dy); shell = np.full((L, L), -1)
for q, (a, b) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (2, 0)]): shell[(dx == a) & (dy == b)] = q
ydir = np.array([0 if abs(int(nn[L // 2, q]) - L // 2) in (1, g.ly - 1) else 1 for q in range(4)]); AR = np.arange(L)[:, None]; I_ = np.arange(L); stag = g.stag; fl = np.array([0, 2, 1, 3])
names = ["mix onsite", "mix field nn", "mix gate", "mix bond", "bond layer", "field counts", "S+S-", "pair hop", "S+S- bare", "pair bare"]
def one(z):
    c = conf[z]; rel = [c, fl[c]]; W = []; 
    for t in (0, 1):
        D = np.exp(st.h0[t, I_, c] + st.h[t, AR, np.arange(g.K)[None], c[:, None], c[g.nb]].sum(1)); w = np.zeros((L, L)); w[AR, g.nbB] = st.B[t][AR, np.arange(g.KB)[None], ((c == 3) * 1)[:, None], c[g.nbB]]; W.append((w * D)[np.where(c >> t & 1)[0]])
    n0 = len(W[0]); WW = np.zeros((n0 + len(W[1]), 2 * L)); WW[:n0, :L] = W[0]; WW[n0:, L:] = W[1]; T = np.linalg.solve((WW @ st.Phi[0]).T, st.Phi[0].T); G = WW.T @ T; g4 = [[G[s * L:(s + 1) * L, q * L:(q + 1) * L] for q in (0, 1)] for s in (0, 1)]
    a0 = np.zeros(4); a1 = np.zeros((2, 4, 4)); a2 = np.zeros((6, 4, 4)); a3 = np.zeros((2, 4, 4)); b1 = np.zeros((2, 4, 4)); fc = np.zeros((4, 5, 5)); nD = (c[nn] == 3).sum(1); nH = (c[nn] == 0).sum(1)
    for s in (0, 1):
        R = rel[s]; m = g4[s][1 - s].diagonal() * stag; np.add.at(a0, R, m); np.add.at(fc, (R, nD, nH), g4[s][s].diagonal())
        occ = np.where(c >> s & 1)[0]; Tm = T[:, (1 - s) * L:][:, :L].T if False else T.T[(slice(0, n0) if s == 0 else slice(n0, None))] if False else None
        Tk = T.reshape(-1, 2 * L)[(slice(0, n0) if s == 0 else slice(n0, None))][:, (1 - s) * L:(2 - s) * L] * stag; sh = shell[occ]; kk, aa = np.where(sh >= 0); np.add.at(a2, (sh[kk, aa], R[occ[kk]], R[aa]), Tk[kk, aa])
        for q in range(4): j = nn[:, q]; np.add.at(a1[ydir[q]], (R, R[j]), m); np.add.at(a3[ydir[q]], (R, R[j]), g4[s][1 - s][I_, j] * stag); np.add.at(b1[ydir[q]], (R, R[j]), g4[s][s][I_, j])
    ex, ph, eb, pb = np.zeros((4, 2, 4, 4))
    for q in range(4):
        j = nn[:, q]; k = (c, c[j]); y = ydir[q]; uu, ud, du, dd = g4[0][0], g4[0][1], g4[1][0], g4[1][1]
        np.add.at(ex[y], k, uu[I_, j] * dd[j, I_] - ud[I_, I_] * du[j, j]); np.add.at(ph[y], k, uu[I_, j] * dd[I_, j] - ud[I_, j] * du[I_, j]); np.add.at(eb[y], k, uu[I_, j] * dd[j, I_]); np.add.at(pb[y], k, uu[I_, j] * dd[I_, j])
    return [v.ravel().astype(np.float32) for v in (a0, a1, a2, a3, b1, fc, ex, ph, eb, pb)]
with mp.get_context("fork").Pool(4) as pool: Rr = pool.map(one, range(n), chunksize=32)
for k, name in enumerate(names): F[name] = np.stack([q[k] for q in Rr])
H.lib.set_threads(4); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); y = np.clip(e, med - 6 * s, med + 6 * s)
for k in F: F[k] = (F[k] - F[k].mean(0)) / (F[k].std(0) + 1e-6 * F[k].std() + 1e-12)
def r2(keys):
    M = np.concatenate([F[k] for k in keys], 1).astype(np.float64); best = -9
    for lam in (1e-2, .1, .3):
        o = []
        for f in (0, 1): a, b = fold == f, fold != f; A = M[a] - M[a].mean(0); ya = y[a] - y[a].mean(); w = sl.solve(A.T @ A / a.sum() + lam * np.eye(M.shape[1]), A.T @ ya / a.sum(), assume_a="pos"); p = (M[b] - M[b].mean(0)) @ w; t = y[b] - y[b].mean(); o.append((2 * (p @ t) - p @ p) / (t @ t))
        best = max(best, np.mean(o))
    return best
for k in ("B", "h0", "h", "O", "t", "J"): print(f"own {k:14s} {F[k].shape[1]:5d} {r2([k]):+.4f}")
base = ["B", "h0", "t0"]; b0 = r2(base); print("base", b0)
for k in names: print(f"+ {k:16s} {F[k].shape[1]:5d} {r2(base + [k]) - b0:+.4f}", flush=True)
print("all one-body", r2(base + names[:6])); print("all", r2(base + names))
