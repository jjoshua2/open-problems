"""Held-out share of the local-energy variance carried by three-site amplitude factors (N-10 counts) on a trained propagator state: counts_gain.py state per"""
import sys, numpy as np, scipy.linalg as sl, hubbf as H, pbf
st, d = pbf.load(sys.argv[1]); per = int(sys.argv[2]); g = st.geo; L = g.L; nn = g.nn; nc = 128; x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 11); st.run(x, r, seeded=False, burn=10, single=True, eloc=False)
oc, oe, ol, info = st.run(x, r, ns=per, thin=3, single=True); conf = oc.transpose(1, 0, 2).reshape(-1, L).copy(); e = oe.T.reshape(-1); n = len(e); fold = (np.arange(n) // per) % 4
cls, sc = pbf.tie(g, gate=True, tieH="stripe", tieT="stripe", orbr=6, freeze=("B", "h", "O", "e0", "e", "h0")); F = {"base": st.evaluate(conf, cls, sc, eloc=False)[3]}
lat = g.lat; sh = {}
for a in range(-2, 3):
    for b in range(-2, 3):
        if 0 < abs(a) + abs(b) <= 2: sh.setdefault((abs(a) + abs(b), a * b != 0), []).append(((lat.x + a) % g.lx) * g.ly + (lat.y + b) % g.ly)
k = np.array([0, 1, 2, 3])[conf]; rel = np.where(k == 0, 0, np.where(k == 3, 1, 2))
def counts(nb):                      # (state of the centre, neighbours doubly occupied, empty, spin parallel to the centre), pooled over spins
    m = len(nb); D = sum((k[:, j] == 3) for j in nb); E = sum((k[:, j] == 0) for j in nb); P = sum((k[:, j] == k) & (rel == 2) for j in nb); c = ((rel * (m + 1) + D) * (m + 1) + E) * (m + 1) + P; w = 3 * (m + 1) ** 3
    return np.stack([np.bincount(c[i], minlength=w) for i in range(n)]).astype(np.float32)
for s, nb in sh.items(): f = counts(nb); F[f"counts {s}"] = f[:, f.sum(0) > 30]
ex = [sum((conf[:, j] == 3) * 1.0 - (conf[:, j] == 0) for j in nn.T[q]) for q in ([0, 1], [2, 3])]; F["axis"] = np.stack([((rel == s) * (ex[0] - ex[1]) ** p).sum(1) for s in range(3) for p in (1, 2)], 1)
med = np.median(e); s = 1.4826 * np.median(abs(e - med)); y = np.clip(e, med - 6 * s, med + 6 * s); F = {q: (f - f.mean(0)) / (f.std(0) + 1e-9) for q, f in F.items()}
def r2(keys):
    M = np.concatenate([F[q] for q in keys], 1).astype(float); best = -9
    for lam in (.01, .1, .3, 1):
        o = []
        for f in range(4): a, b = fold != f, fold == f; w = sl.solve(M[a].T @ M[a] / a.sum() + lam * np.eye(M.shape[1]), M[a].T @ (y[a] - y[a].mean()) / a.sum(), assume_a="pos"); p = (M[b] - M[b].mean(0)) @ w; t = y[b] - y[b].mean(); o.append((2 * p @ t - p @ p) / (t @ t))
        best = max(best, np.mean(o))
    return best
print("E", e.mean() / L, "var/L", e.var() / L, "n", n)
for q in F: print(q, F[q].shape[1], f"alone {r2([q]):+.4f}", f"with base {r2(['base', q]):+.4f}")
print("all counts", f"{r2([q for q in F if q != 'base']):+.4f}", "with base", f"{r2(list(F)):+.4f}")
