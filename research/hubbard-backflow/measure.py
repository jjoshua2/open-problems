"""Independent energy of a trained state from random starts: measure.py state out.npz seed chains burn per   (two sweeps apart; blocks of 16 are saved, a rerun continues)"""
import sys, os, time, numpy as np, hubbf as H, pbf
f, out, seed, nc, burn, per = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]); st, _ = pbf.load(f); L = st.geo.L
def rhat(a): n = a.shape[1] // 2; h = np.concatenate([a[:, :n], a[:, n:2 * n]]); w = h.var(1, ddof=1).mean(); return np.sqrt((n - 1) / n + h.mean(1).var(ddof=1) / w)
if os.path.exists(out): d = np.load(out); x, r, E, lp = d["x"], d["r"], d["E"], d["lp"]
else: x = H.random_conf(st.geo.lat, nc, *st.N, seed); r = H.seeds(nc, seed); st.run(x, r, seeded=False, burn=burn, single=True, eloc=False); st.run(x, r, burn=20, eloc=False); E = lp = np.empty((nc, 0))
while E.shape[1] < per:
    t = time.time(); _, oe, ol, i = st.run(x, r, ns=16, thin=2); E = np.concatenate([E, oe.T], 1); lp = np.concatenate([lp, ol.T], 1); np.savez(out + ".tmp.npz", x=x, r=r, E=E, lp=lp); os.replace(out + ".tmp.npz", out); n = E.shape[1]; m = E.mean(1)
    print(f"{E.size} samples E/site {E.mean() / L:.6f} +- {m.std(ddof=1) / np.sqrt(nc) / L:.6f} (chain means) R-hat energy {rhat(E):.4f} log psi {rhat(lp):.4f} halves {(E[:, n // 2:].mean() - E[:, :n // 2].mean()) / L:+.6f} drift {i[1]:.0e} {oe.size / (time.time() - t):.0f}/s", flush=True)
