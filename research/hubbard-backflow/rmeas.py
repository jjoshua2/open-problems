"""energy of full states sampled from themselves: rmeas.py chains per thin burn seed state..., from random starts (seed < 0: from the stored chains)"""
import sys, time, numpy as np, cbf, rbf, hubbf as H
nc, per, thin, burn, seed = map(int, sys.argv[1:6])
for f in sys.argv[6:]:
    st, d = cbf.load(f); L = st.geo.L; R = rbf.Resp(st, float(d["tau"]), bool(d["diag"])); c, c0 = d["coef"], float(d["c0"]); x = d["x"][np.arange(nc) % len(d["x"])].copy() if seed < 0 else H.random_conf(st.geo.lat, nc, (st.N + 1) // 2, st.N // 2, seed); r = H.seeds(nc, abs(seed)); t = time.time()
    st.run(x, r, burn=burn if seed > 0 else 10, ns=0, eloc=False); R.run(c, c0, x, r, burn=burn, ns=0, eloc=False); tb = time.time() - t; _, e, _, info = R.run(c, c0, x, r, ns=per, thin=thin); e /= L; m, s, s0 = H.blockerr(e); print(f"{f.split('/')[-1]} E/site {m:.6f} +- {s:.6f} var/L {e.var() * L:.4f} tau {(s / s0) ** 2:.1f} n {e.size} burn {tb:.0f}s total {time.time() - t:.0f}s", info, flush=True)
