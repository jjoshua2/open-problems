"""Which parameter groups carry energy signal beyond the sampled points? Kernel ridge regression of E_loc on the tangent kernels, trained on half the samples and tested on the other half (whole chains held out)."""
import sys, time, numpy as np, scipy.linalg as sl, hubbf as H, start, itertools
f, ns, K = sys.argv[1], int(sys.argv[2]), 4
if f.startswith("start:"):
    lx, ly, nup, lam, ref = map(int, f[6:].split(",")); lat, Z, c, w, u, _ = start.start(lx, ly, lam, None, ref); Z = Z / np.sqrt((Z ** 2).sum(1).mean()); v = 0 * w; W = H.tensor(lat, Z, c)
else: d = np.load(f); lat = H.Lattice(int(d["lx"]), int(d["ly"])); Z, c, w, u, v = [d[k] for k in ("Z", "c", "w", "u", "v")]; nup = int(d["nup"]); W = H.tensor(lat, Z, c) + (d["dW"] if "dW" in d else 0)
L, N = lat.L, Z.shape[1]; per = int(sys.argv[3]) if len(sys.argv) > 3 else 8
st = H.State(lat, W, w, u, v); nc = 128; x = H.random_conf(lat, nc, nup, nup, 5); r = H.seeds(nc, 6); st.run(x, r, seeded=False, burn=100, single=True, eloc=False); per_ = ns // nc
oc, oe, ol, info = st.run(x, r, ns=per_, thin=2, single=True); conf = oc.transpose(1, 0, 2).reshape(-1, L).copy(); e = oe.T.reshape(-1); print("E", e.mean() / L, "var", e.var() / L, info)
_, _, _, G, _ = st.evaluate(conf, eloc=False, G=True); n = len(conf); B = (H.C(L), H.C(N), H.C(4), H.P(lat.nn), H.P(lat.nb), H.C(n), H.P(conf), H.P(G)); c = np.ascontiguousarray(c)
Ks = {}
for k, a, b in (("W", 1, 0), ("Z", 0, 1)): T = np.zeros((n, n)); H.lib.gram(*B, H.P(c), H.D(a), H.D(b), H.P(T)); Ks[k] = T
g = np.zeros((n, 2 * L, lat.E), np.float32); H.lib.coefgrad(*B, H.P(np.ascontiguousarray(Z)), H.P(g)); H.lib.set_threads(4); g = g.reshape(n, -1); Ks["C"] = (g @ g.T).astype(float)
cx = np.arange(L) % lat.ly % per; gt = np.zeros((n, 2, per, lat.E), np.float32); [np.add.at(gt, (slice(None), t, cx), g.reshape(n, 2, L, -1)[:, t]) for t in (0, 1)]; gt = gt.reshape(n, -1) / np.sqrt(L / per); Ks["Ct"] = (gt @ gt.T).astype(float)
up, dn = conf & 1, conf >> 1; q = [(up + dn - 1.), (up - dn) * 1., ((up + dn) != 1) * 1.]
SH = np.empty((L, L), np.int32); 
for s in range(L): SH[:, s] = ((lat.x + s // lat.ly) % lat.lx) * lat.ly + (lat.y + s % lat.ly) % lat.ly
def J(a, b, per): o = np.stack([[(a[:, I] * b[:, SH[I, s]]).sum(1) for s in range(L)] for I in [np.where(lat.y % per == k)[0] for k in range(per)]]).reshape(per * L, n).T / np.sqrt(L / per); return o
for k, a in zip("qsp", q): o = J(a, a, 1); Ks["J" + k] = o @ o.T
for k in Ks: Ks[k] = Ks[k] / np.diag(Ks[k] - Ks[k].mean(0)).mean()
np.savez("/tmp/ks.npz", e=e, **Ks); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); y = np.clip(e, med - 6 * s, med + 6 * s)
fold = (np.arange(n) // per_) % 2
def score(ws):
    T = sum(w_ * Ks[k] for k, w_ in ws.items()); out = []
    for lam in (3e-4, 1e-3, 3e-3, 1e-2, 3e-2, .1, .3, 1.):
        r2 = []
        for f in (0, 1):
            a, b = fold == f, fold != f; A = T[np.ix_(a, a)]; ma = A.mean(0); mm = A.mean(); Ac = A - ma - ma[:, None] + mm; yy = y[a] - y[a].mean(); al = sl.solve(Ac + lam * np.trace(Ac) / a.sum() * np.eye(a.sum()) * 1.0 * np.sqrt(a.sum()), yy, assume_a="pos"); p = T[np.ix_(b, a)] @ (al - al.mean()); p -= p.mean(); t = y[b] - y[b].mean(); r2.append((2 * (p @ t) - p @ p) / (t @ t))
        out.append(np.mean(r2))
    return out
print("test R^2 for shifts 3e-4 .. 1 (x sqrt(n) x mean diagonal)")
for ws in (dict(Z=1), dict(W=1), dict(C=1), dict(Ct=1), dict(Jq=1, Js=1, Jp=1), dict(Z=1, Jq=1, Js=1, Jp=1), dict(Z=1, Ct=1, Jq=1, Js=1, Jp=1), dict(Z=1, W=1, Ct=1, Jq=1, Js=1, Jp=1), dict(W=1, Ct=1, Jq=1, Js=1, Jp=1), dict(W=1, C=1, Ct=1, Jq=1, Js=1, Jp=1)): print(ws, np.round(score(ws), 4))
