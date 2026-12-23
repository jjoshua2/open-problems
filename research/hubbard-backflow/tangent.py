"""Which extension of a trained propagator state would help? Held-out regression of the local energy on the tangent features of each candidate (all first order around the trained state)."""
import sys, time, numpy as np, scipy.linalg as sl, hubbf as H, pbf
st, d = pbf.load(sys.argv[1]); per = int(sys.argv[2]); g = st.geo; L = g.L; lat = g.lat; nc = 128; x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 9); st.run(x, r, seeded=False, burn=20, single=True, eloc=False)
oc, oe, ol, info = st.run(x, r, ns=per, thin=4, single=False); conf = oc.transpose(1, 0, 2).reshape(-1, L).copy(); e = oe.T.reshape(-1); n = len(e); print("E", e.mean() / L, "var", e.var(), "n", n); fold = (np.arange(n) // per) % 2
GATE = bool((st.B != st.B[..., :1, :1]).any()); cls, sc = pbf.tie(g, gate=GATE, tieB="uniform", tieH="stripe", tieT="stripe", orbr=6); O = st.evaluate(conf, cls, sc, eloc=False)[3]; F = {q: O[:, a:b] for q, (a, b) in cls["ranges"].items()}
c2, s2 = pbf.tie(g, gate=True, tieB="stripe", tieH="stripe", tieT="stripe", tieJ="stripe", orbr=20); O2 = st.evaluate(conf, c2, s2, eloc=False)[3]; F.update({"stripe " + q: O2[:, a:b] for q, (a, b) in c2["ranges"].items()})
# site tables per sample
K4 = 4; nn = lat.nn; h_slots = g.K
def rel(c, t): return c if t == 0 else np.array([0, 2, 1, 3], np.int8)[c]           # state seen from spin t: 1 = same spin, 2 = opposite
AR = np.arange(L)[:, None]
dx = np.abs(lat.x[:, None] - lat.x[None]); dx = np.minimum(dx, g.lx - dx); dy = np.abs(lat.y[:, None] - lat.y[None]); dy = np.minimum(dy, g.ly - dy); shell = np.full((L, L), -1); ns = 0
for a, b in [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (2, 0)]: shell[(dx == a) & (dy == b)] = ns; ns += 1
X = pbf.expA(pbf.hop(lat), 0.2); Xi = pbf.expA(pbf.hop(lat), -0.2); XPhi = [Xi @ p for p in st.Phi]
co, nco = g.classes(orbr=4)["O"]; co0 = co[0].ravel(); keep = co0 >= 0; cn = np.sqrt(np.bincount(co0[keep], minlength=nco))
far = {"field r3": [(1, 2), (2, 1), (0, 3), (3, 0)], "field r4": [(2, 2), (1, 3), (3, 1), (0, 4)]}; FN = {k: [np.where((dx == a) & (dy == b))[1].reshape(L, -1) for a, b in v] for k, v in far.items()}
corner = [(0, 2), (0, 3), (1, 2), (1, 3)]; line = [(0, 1), (2, 3)]
names = ["bond layer", "bond layer 2", "exchange", "pair hop", "field r3", "field r4", "field corners", "field lines", "J corners", "J lines", "gate", "layer before", "layer after", "field counts", "pairing", "J counts", "layer before nn", "layer after nn"]; P = {k: [] for k in names}; t0 = time.time()
import multiprocessing as mp
def one(i):
    c = conf[i]; out = {}; U = []; gate = np.zeros((ns, 4, 4)); lb = np.zeros(4); la = np.zeros(4); fc = np.zeros((4, 5, 5)); lbn = np.zeros((2, 4, 4)); lan = lbn.copy()
    nD = (c[nn] == 3).sum(1); nH = (c[nn] == 0).sum(1); fr = {k: np.zeros((4, 4, 4)) for k in far}; pc = np.zeros((4, 4, 4)); pl = np.zeros((2, 4, 4, 4)); Jc = np.zeros((4, 4, 4)); Jl = np.zeros((2, 4, 4, 4)); so = lambda u, v: (np.minimum(u, v), np.maximum(u, v))
    for u, v in corner: np.add.at(Jc, (c, *so(c[nn[:, u]], c[nn[:, v]])), 1.0)
    for q_, (u, v) in enumerate(line): np.add.at(Jl[q_], (c, *so(c[nn[:, u]], c[nn[:, v]])), 1.0)
    jc = np.zeros((4, 5, 5)); np.add.at(jc, (c, nD, nH), 1.0)
    GG = []; bl = np.zeros((2, 4, 4)); bl2 = np.zeros((3, 4, 4))
    for t in (0, 1):
        occ = np.where(c >> t & 1)[0]; D = np.exp([st.h0[t, a, c[a]] + st.h[t, a, np.arange(h_slots), c[a], c[g.nb[a]]].sum() for a in range(L)]); Wf = np.zeros((L, L)); Wf[AR, g.nbB] = st.B[t][AR, np.arange(g.KB)[None], ((c == 3) * 1)[:, None], c[g.nbB]]; Wf = Wf * D; W = Wf[occ]; Mi = np.linalg.inv(W @ st.Phi[t]); T = (st.Phi[t] @ Mi).T; U.append(W.T @ Mi.T); s = rel(c, t)
        Gt = W.T @ T; GG.append((Gt, s))        # Gt[a, b] = sum_k W[r_k, a] T[k, b]
        for dd in range(4): np.add.at(bl[dd // 2], (s, s[nn[:, dd]]), Gt[np.arange(L), nn[:, dd]])
        for dd in range(4, h_slots): np.add.at(bl2[(0 if dd < 8 else 1 if dd < 10 else 2)], (s, s[g.nb[:, dd]]), Gt[np.arange(L), g.nb[:, dd]])
        Y = T * W; sh = shell[occ]; m = sh >= 0; kk, aa = np.where(m); np.add.at(gate, (sh[m], s[occ[kk]], s[aa]), Y[m])
        q = (X[occ] * (T @ (Xi @ Wf).T)).sum(0); np.add.at(lb, s, q)                  # sum_k X[r_k, j] (X^-1 B D T^T)[j, k]
        Q = (XPhi[t] @ Mi @ (W @ X)).diagonal() if False else np.einsum("jk,kj->j", XPhi[t] @ Mi, W @ X); np.add.at(la, s, Q)
        gd = (Y).sum(0); np.add.at(fc, (s, nD, nH), gd)
        for k_, v_ in FN.items():
            for q_, m_ in enumerate(v_):
                for w_ in range(m_.shape[1]): np.add.at(fr[k_][q_], (s, s[m_[:, w_]]), gd)
        for u, v in corner: np.add.at(pc, (s, *so(s[nn[:, u]], s[nn[:, v]])), gd)
        for q_, (u, v) in enumerate(line): np.add.at(pl[q_], (s, *so(s[nn[:, u]], s[nn[:, v]])), gd)
        for dd in range(4): np.add.at(lbn, (dd // 2, s, s[nn[:, dd]]), q); np.add.at(lan, (dd // 2, s, s[nn[:, dd]]), Q)
    ex = np.zeros((2, 4, 4)); ph = np.zeros((2, 4, 4)); (G0, _), (G1, _) = GG; I_ = np.arange(L)
    for dd in range(4): j_ = nn[:, dd]; np.add.at(ex[dd // 2], (c, c[j_]), G0[I_, j_] * G1[j_, I_]); np.add.at(ph[dd // 2], (c, c[j_]), G0[I_, j_] * G1[I_, j_])
    f = (U[0] @ U[1].T).ravel(); pr = np.bincount(co0[keep], f[keep], nco) / cn
    return [v.ravel().astype(np.float32) for v in (bl, bl2, ex, ph, fr["field r3"], fr["field r4"], pc, pl, Jc, Jl, gate, lb, la, fc, pr, jc, lbn, lan)]
H.lib.set_threads(1)
with mp.get_context("fork").Pool(4) as pool: R = pool.map(one, range(n), chunksize=64)
for k, name in enumerate(names): F[name] = np.stack([r_[k] for r_ in R])
H.lib.set_threads(4); print("features", round(time.time() - t0), "s"); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); y = np.clip(e, med - 6 * s, med + 6 * s)
for k in F: F[k] = (F[k] - F[k].mean(0)) / (F[k].std(0) + 1e-6 * F[k].std() + 1e-12)
def r2(keys):
    M = np.concatenate([F[k] for k in keys], 1).astype(np.float64); best = -9
    for lam in (1e-3, 1e-2, 3e-2, .1, .3):
        o = []
        for f in (0, 1): a, b = fold == f, fold != f; A = M[a] - M[a].mean(0); ya = y[a] - y[a].mean(); w = sl.solve(A.T @ A / a.sum() + lam * np.eye(M.shape[1]), A.T @ ya / a.sum(), assume_a="pos"); p = (M[b] - M[b].mean(0)) @ w; t = y[b] - y[b].mean(); o.append((2 * (p @ t) - p @ p) / (t @ t))
        best = max(best, np.mean(o))
    return best
base = ["B", "h0", "t0"]; b0 = r2(base); print(f"base {b0:.4f}")
for k in ["bond layer", "bond layer 2", "exchange", "pair hop", "field counts", "field lines"]: print(f"+ {k:16s} {F[k].shape[1]:5d} {r2(base + [k]) - b0:+.4f}", flush=True)
print("all local", r2(base + [k for k in names if k not in ("pairing", "exchange", "pair hop")])); print("all", r2(base + [k for k in names if k != "pairing"]))
