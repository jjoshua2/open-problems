"""Move the neighbour-count table cn of a state into its one- and two-site tables (least squares over its own samples) and set it to zero: absorb.py in out"""
import sys, numpy as np, pbf, hubbf as H
st, d = pbf.load(sys.argv[1]); g = st.geo; L = g.L; nc = 64; x = d["x"][:nc].copy(); r = H.seeds(nc, 3); oc, _, _, _ = st.run(x, r, seeded=False, burn=5, ns=16, thin=2, single=True, eloc=False); c = oc.reshape(-1, L); n = c[:, g.nn]          # n (samples, sites, 4)
one = (c == 1) | (c == 2); code = (((np.where(one, 2, c == 3) * 5 + (n == 3).sum(2)) * 5 + (n == 0).sum(2)) * 5 + np.where(one, (n == c[..., None]).sum(2), 0)); y = st.cn[code].ravel(); cl = np.where(one, 2, c == 3).ravel()
F = np.concatenate([np.eye(3)[cl], np.eye(3)[cl] * (n == 3).sum(2).ravel()[:, None], np.eye(3)[cl] * (n == 0).sum(2).ravel()[:, None], (one * np.where(one, (n == c[..., None]).sum(2), 0)).ravel()[:, None]], 1); w = np.linalg.lstsq(F.T @ F + 1e-6 * np.eye(10), F.T @ y, rcond=None)[0]; print("rms of the count term", y.std(), "left over", (y - F @ w).std())
cls = np.array([0, 2, 2, 1]); k = {q: getattr(st, q).copy() for q in st.KEYS}; k["cn"] = np.zeros(375); k["t0"] = k["t0"] + w[cls][None]; T = np.zeros((4, 4))
for a in range(4): T[a, 3] = w[3 + cls[a]]; T[a, 0] = w[6 + cls[a]]
T[1, 1] += w[9]; T[2, 2] += w[9]; assert g.K == 4; k["t"] = k["t"] + T[None, None]; pbf.PState(g, *st.N, st.Phi, st.U, **k).save(sys.argv[2], x=d["x"])
