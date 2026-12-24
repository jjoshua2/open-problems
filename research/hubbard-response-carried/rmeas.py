"""Energy of a state with its response from random starts, double precision: rmeas.py state.npz out.npz seed chains per [burn]   resumable, blocks of 8 a chain"""
import sys, os, time, numpy as np, hubbf as H, pbf, resplib as Q
f, out, seed, nc, per = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:6]); burn = int(sys.argv[6]) if len(sys.argv) > 6 else 60; st, d = pbf.load(f); co, c0 = d["coef"], float(d["c0"]); L = st.geo.L; R = Q.Resp(st, single=False)
if os.path.exists(out): z = np.load(out); x, r, E, lp = z["x"], z["r"], z["E"], z["lp"]
else: x = H.random_conf(st.geo.lat, nc, *st.N, seed); r = H.seeds(nc, seed); st.run(x, r, seeded=False, burn=200, single=True, eloc=False); R.run(co, c0, x, r, burn=burn, eloc=False); E = lp = np.empty((nc, 0))
rh = lambda a: (lambda n, h: np.sqrt((n - 1) / n + h.mean(1).var(ddof=1) / h.var(1, ddof=1).mean()))(a.shape[1] // 2, np.concatenate([a[:, :a.shape[1] // 2], a[:, a.shape[1] // 2:2 * (a.shape[1] // 2)]]))
while E.shape[1] < per:
    t = time.time(); _, oe, ol, i = R.run(co, c0, x, r, ns=8, thin=3); E = np.concatenate([E, oe.T], 1); lp = np.concatenate([lp, ol.T], 1); np.savez(out + ".tmp.npz", x=x, r=r, E=E, lp=lp); os.replace(out + ".tmp.npz", out); m = E.mean(1); n = E.shape[1]
    print(f"{E.size} E/site {E.mean() / L:.6f} +- {m.std(ddof=1) / np.sqrt(nc) / L:.6f} var {E.var() / L:.4f} R-hat {rh(E):.4f} logpsi {rh(lp):.4f} halves {(E[:, n // 2:].mean() - E[:, :n // 2].mean()) / L:+.6f} acc {i[0]:.3f} drift {i[1]:.0e} {oe.size / (time.time() - t):.0f}/s", flush=True)
