"""Held-out share of the local-energy variance carried by two-body operators inserted between the gates and the orbitals of a one-determinant state,
  <x| G (1 + sum_ij V(i-j) o_i o_j) |Phi> / <x| G |Phi>, by Wick's theorem from g = <x| G c+_a c_b |Phi> / <x| G |Phi>; also redoes the one-body screen. usage: state per"""
import sys, time, numpy as np, scipy.linalg as sl, hubbf as H, pbf, multiprocessing as mp
st, d = pbf.load(sys.argv[1]); per = int(sys.argv[2]); g = st.geo; L = g.L; lat = g.lat; nn = g.nn; nc = 128; x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 9); st.run(x, r, seeded=False, burn=10, single=True, eloc=False)
oc, _, _, _ = st.run(x, r, ns=per, thin=3, single=True, eloc=False); conf = oc.transpose(1, 0, 2).reshape(-1, L).copy(); n = len(conf); fold = (np.arange(n) // per) % 4
cls, sc = pbf.tie(g, gate=True, tieH="stripe", tieT="stripe", orbr=6); e, l0, sg0, O, _ = st.evaluate(conf, cls, sc); print("E", e.mean() / L, "var/L", e.var() / L, "n", n, flush=True); H.lib.set_threads(1)
dx = np.abs(lat.x[:, None] - lat.x[None]); dx = np.minimum(dx, g.lx - dx); dy = np.abs(lat.y[:, None] - lat.y[None]); dy = np.minimum(dy, g.ly - dy); u, sh = np.unique(dx * 100 + dy, return_inverse=True); sh = sh.reshape(L, L); nsh = len(u); near = (dx + dy).ravel()
AR = np.arange(L)[:, None]; I_ = np.arange(L); eta = g.stag; fl = np.array([0, 2, 1, 3]); yd = np.array([0, 0, 1, 1]) if (lat.x[nn[0, 0]] == lat.x[0]) else np.array([1, 1, 0, 0])
pick = lambda a: np.bincount(sh.ravel(), weights=a.ravel(), minlength=nsh)
def one(z):
    c = conf[z]; WW = []
    for t in (0, 1):
        k = np.where(c >> t & 1)[0]; D = np.exp(st.h0[t, I_, c] + st.h[t, AR, np.arange(g.K)[None], c[:, None], c[g.nb]].sum(1)); X = st.e0[t, I_, c] + st.e[t, AR, np.arange(g.K)[None], c[:, None], c[g.nb]].sum(1)
        w = np.zeros((L, L)); w[AR, g.nbB] = st.B[t][AR, np.arange(g.KB)[None], ((c == 3) * 1)[:, None], c[g.nbB]]; w = (w * D)[k]; WW.append(np.concatenate([w, w * X] if t == 0 else [w * X, w], 1))
    W = np.concatenate(WW); M = W @ st.Phi[0]; T = np.linalg.solve(M.T, st.Phi[0].T); G = W.T @ T        # G[a, b]: a the gate side, b the orbital side
    uu, ud, du, dd = G[:L, :L], G[:L, L:], G[L:, :L], G[L:, L:]; q = {"1": (uu + dd).diagonal(), "z": (uu - dd).diagonal(), "x": (ud + du).diagonal() * eta, "y": (ud - du).diagonal() * eta}
    f = [pick(np.multiply.outer(q[a], q[b])) for a, b in ("11", "zz", "xx", "yy", "1x")]; et = np.multiply.outer(eta, eta); T_ = np.transpose
    f += [pick(a) for a in (uu * T_(uu) + dd * T_(dd), ud * T_(du) + du * T_(ud), (uu * T_(dd) + dd * T_(uu)) * et, (ud * T_(ud) + du * T_(du)) * et)]
    rel = [c, fl[c]]; hop = np.zeros((2, 4, 4)); fh = np.zeros((2, 4, 4)); g4 = [[uu, ud], [du, dd]]
    for s in (0, 1):
        R = rel[s]
        for a in range(4): j = nn[:, a]; np.add.at(hop[yd[a]], (R, R[j]), g4[s][s][I_, j]); np.add.at(fh[yd[a]], (R, R[j]), g4[s][1 - s][I_, j] * eta)
    ex = np.zeros((2, 4, 4)); ph = ex.copy()
    for a in range(4): j = nn[:, a]; k = (c, c[j]); np.add.at(ex[yd[a]], k, uu[I_, j] * dd[j, I_] - ud[I_, I_] * du[j, j]); np.add.at(ph[yd[a]], k, uu[I_, j] * dd[I_, j] - ud[I_, j] * du[I_, j])
    return np.linalg.slogdet(M)[1], [np.concatenate(f[:5]).astype(np.float32), np.concatenate(f[5:]).astype(np.float32)] + [v.ravel().astype(np.float32) for v in (hop, fh, ex, ph)]
with mp.get_context("fork").Pool(4) as pool: Rr = pool.map(one, range(n), chunksize=32)
bare = pbf.PState(g, *st.N, st.Phi, st.U, **{k: getattr(st, k) * (k in ("B", "h0", "h", "e0", "e")) for k in st.KEYS}); print("matrices here against the engine: max |d log det|", abs(np.array([q[0] for q in Rr[:64]]) - bare.evaluate(conf[:64], eloc=False)[1]).max())
F = {"own": O}
for k, name in enumerate(("inner direct", "inner exchange", "hop", "flip hop", "bond exchange", "bond pair")): F[name] = np.stack([q[1][k] for q in Rr])
np.savez("/tmp/inner.npz", e=e, **{k.replace(" ", "_"): v for k, v in F.items()}); H.lib.set_threads(4); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); y = np.clip(e, med - 6 * s, med + 6 * s)
for k in F: v = F[k]; lo, hi = np.percentile(v, [.1, 99.9], axis=0); v = np.clip(v, lo, hi); F[k] = (v - v.mean(0)) / (v.std(0) + 1e-9)
def r2(keys):
    M = np.concatenate([F[k] for k in keys], 1).astype(np.float64); best = -9; A = [M[fold != f] for f in range(4)]; S = [a.T @ a / len(a) for a in A]
    for lam in (1e-2, .1, .3, 1, 3):
        o = []
        for f in range(4): b = fold == f; ya = y[~b]; w = sl.solve(S[f] + lam * np.eye(M.shape[1]), A[f].T @ (ya - ya.mean()) / len(ya), assume_a="pos"); p = (M[b] - M[b].mean(0)) @ w; t = y[b] - y[b].mean(); o.append((2 * (p @ t) - p @ p) / (t @ t))
        best = max(best, np.mean(o))
    return best
for k in F: print(f"{k:16s} {F[k].shape[1]:5d} {r2([k]):+.4f}", flush=True)
print("all inner", f"{r2(['inner direct', 'inner exchange']):+.4f}", "bond both", f"{r2(['bond exchange', 'bond pair']):+.4f}", "inner and bond", f"{r2(['inner direct', 'inner exchange', 'bond exchange', 'bond pair']):+.4f}", "inner direct and bond", f"{r2(['inner direct', 'bond exchange', 'bond pair']):+.4f}", "with hops", f"{r2([k for k in F if k != 'own']):+.4f}")
