"""energy without response: e0.py chains burn samples seed state.npz ..."""
import sys, time, numpy as np, ppf, hubbf as H
nc, bu, ns, seed = map(int, sys.argv[1:5])
for f in sys.argv[5:]: t = time.time(); s, d = ppf.load(f); x = H.random_conf(s.geo.lat, nc, s.N // 2, s.N // 2, seed); r = H.seeds(nc, seed); s.run(x, r, burn=bu, ns=0, eloc=False); o = s.run(x, r, ns=ns, thin=3)[1] / s.geo.L; print(f, f"{o.mean():.5f} +- {o.mean(0).std(ddof=1) / nc ** .5:.5f} var/L {o.var() * s.geo.L:.3f} by sample {np.round(o.mean(1), 4)} {time.time() - t:.0f}s", flush=True)
