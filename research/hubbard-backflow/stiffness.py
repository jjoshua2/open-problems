"""Energy against the size of the order: the fitted one-body Hamiltonian of a state with its spin part (or its site field) scaled, all tables kept.
stiffness.py state.npz chains samples thin burn seed spin|charge factors..."""
import sys, numpy as np, cbf, meanfield as mf, obs, oana, hubbf as H
st, d = cbf.load(sys.argv[1]); nc, ns, thin, burn, seed = map(int, sys.argv[2:7]); kind = sys.argv[7]; par = mf.fit(st); g = st.geo; L = g.L; l = g.lat
site = {k: v for k, v in par.items() if k[0] == 0 and k[2] == 0 and k[3] == 0}; mean = np.mean(list(site.values())); rows = np.minimum(l.y % g.lam, g.lam - 1 - l.y % g.lam)
a, b = np.triu_indices(L, 1); dx = np.abs(l.x[a] - l.x[b]); dx = np.minimum(dx, g.lx - dx); dy = np.abs(l.y[a] - l.y[b]); dy = np.minimum(dy, g.ly - dy); far = np.flatnonzero(dx + dy >= 5)[::7]; m = np.array([.047, .151, .249, .306]); z = l.y % (2 * g.lam); prof = m[rows] * np.where(z < g.lam, 1, -1) * (-1.) ** (l.x + l.y); W = prof[a[far]] * prof[b[far]]; pr = np.stack([a, b], 1)[far]; c = np.cos(2 * np.pi * (l.y + .5) / g.lam)
for f in map(float, sys.argv[8:]):
    p = {k: v * (f if kind == "spin" and k[0] == 1 else 1) for k, v in par.items()}
    if kind == "charge": p.update({k: mean + f * (v - mean) for k, v in site.items()})
    s = cbf.State(g, st.N, mf.orbitals(p, g, st.N), st.b, U=st.U, prof=st.prof, **{q: getattr(st, q) for q in cbf.KEYS[2:] if q != "prof"}); oc, oe, _, _ = obs.sample(s, nc, ns, thin, burn, seed, d["x"]); x = oc[::4].reshape(-1, L).copy(); M2 = (obs.flip(s, x, pr) @ W).reshape(-1, nc).mean(0) / (W ** 2).sum(); h = ((oc == 0) * 1. - (oc == 3)).reshape(-1, L) @ c * 2 / L
    print(f"{kind} x {f:.2f}  E {oe.mean():.5f} +- {oe.mean(0).std(ddof=1) / np.sqrt(nc):.5f}  moment / reference {np.sqrt(M2.mean()):.4f} +- {M2.std(ddof=1) / np.sqrt(nc) / 2:.4f}  charge wave {h.mean():.4f}", flush=True)
