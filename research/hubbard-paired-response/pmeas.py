"""energy with the response: pmeas.py state.npz chains samples thin burn seed"""
import sys, time, numpy as np, ppf, prf, hubbf as H
s, d = ppf.load(sys.argv[1]); nc, ns, th, bu, seed = map(int, sys.argv[2:7]); L = s.geo.L; R = prf.Resp(s); x = H.random_conf(s.geo.lat, nc, s.N // 2, s.N // 2, seed); r = H.seeds(nc, seed); t = time.time(); s.run(x, r, burn=80, ns=0, eloc=False); o = R.run(d["coef"], float(d["c0"]), x, r, burn=bu, ns=ns, thin=th); e = o[1] / L
print(sys.argv[1], f'{np.nanmean(e):.6f} +- {e.mean(0).std(ddof=1) / nc ** .5:.6f} var/L {e.var() * L:.4f} acc {o[3][0]:.3f} drift {o[3][1]:.1e} bad {o[3][2]} {time.time() - t:.0f}s', flush=True)
