"""How fast the energy can still fall, by block of parameters, from held-out samples: slope.py state.npz chains per
Half the chains give the natural-gradient direction d = -S^-1 f, the other half its slope 2 f.d and size d.S.d. In an ideal quadratic valley with
local curvature h (in t, twice the excitation energy) the gain is slope^2 / (4 h d.S.d); the table shows it for h = 1. Energies per site."""
import sys, numpy as np, scipy.linalg as sl, cbf, hubbf as H
st, d = cbf.load(sys.argv[1]); nc, per = map(int, sys.argv[2:4]); L = st.geo.L; cls = cbf.classes(st.geo); sc = 1 / np.sqrt(cls["size"]); N2 = st.N // 2
x = d["x"][np.arange(nc) % len(d["x"])].copy() if "x" in d else H.random_conf(st.geo.lat, nc, N2, N2, 3); r = H.seeds(nc, 77); st.run(x, r, burn=10 if "x" in d and nc <= len(d["x"]) else 40, eloc=False)
oc, oe, _, _ = st.run(x, r, ns=per); _, _, _, O, _ = st.evaluate(oc.reshape(-1, L), cls, eloc=False); e = oe.reshape(-1); m = np.median(e); s = 1.4826 * np.median(abs(e - m)); e = np.clip(e, m - 6 * s, m + 6 * s)
half = np.tile(np.arange(nc) % 2, per); O = O * sc.astype(np.float32); print(f"{sys.argv[1]} E {oe.mean() / L:.5f} +- {oe.mean(0).std(ddof=1) / L / np.sqrt(nc):.5f} var/L {e.var() / L:.4f} n {len(e)}")
def moments(k): q = O[half == k]; q = q - q.mean(0); ee = e[half == k]; return (q.T @ q).astype(float) / len(q), q.T.astype(float) @ (ee - ee.mean()) / len(q)
M = [moments(0), moments(1)]; names = [k[1:] for k in cls if k[0] == "r"]; ix = {k: np.arange(*cls["r" + k]) for k in names}
groups = {"all": names, "orbitals+pairs+hops": ["b", "hop", "kap", "O", "J"], "tables": ["f0", "fm", "ja"], **{k: [k] for k in names}}
for g, ks in groups.items():
    i = np.concatenate([ix[k] for k in ks]); row = []
    for lam in (1e-4, 1e-3, 1e-2, 1e-1):
        t = []
        for a, b in ((0, 1), (1, 0)): S, f = M[a]; D = -sl.solve(S[np.ix_(i, i)] + lam * np.eye(len(i)), f[i], assume_a="pos"); S2, f2 = M[b]; t.append((2 * f2[i] @ D, D @ S2[np.ix_(i, i)] @ D))
        u, v = np.mean(t, 0); row.append(f"{lam:g}: slope {u / L:+.5f} size {v / L:.5f} gain {min(u, 0) ** 2 / 4 / v / L:.5f}")
    print(f"{g:20s} {len(i):5d}  " + " | ".join(row))
