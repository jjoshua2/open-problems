"""samples of the full state psi1 = psi0 phi with everything needed to add the parent's own local energy: pfeath.py state.npz out samples chains burn seed
saved, divided by phi: f (response features, then 1, then e0 = H psi0 / psi0) and fh (H on f psi0, over psi0)"""
import sys, time, numpy as np, ppf, prf, factor, hubbf as H
s, d = ppf.load(sys.argv[1]); out, ns, nc, burn, seed = sys.argv[2], *map(int, sys.argv[3:7]); L = s.geo.L; R = prf.Resp(s); C, c0 = d["coef"], float(d["c0"]); A = float(d["ce"]) if "ce" in d else 0.
x = H.random_conf(s.geo.lat, nc, s.N // 2, s.N // 2, seed); r = H.seeds(nc, seed); t = time.time(); s.run(x, r, burn=60, ns=0, eloc=False); R.run(C, c0, x, r, burn=burn, ns=0, eloc=False); F, Hf, E = [], [], []
for k in range(ns):
    R.run(C, c0, x, r, burn=3, ns=0, eloc=False); f, h, e, *_ = R.feat(x); e0, _, dg, mv = factor.table(s, x); h2 = np.array([dg[i] * e0[i] + mv[i][0] @ mv[i][1] for i in range(nc)]); assert abs(e0 - e).max() < 1e-6 * L, abs(e0 - e).max(); p = c0 + f @ C
    F.append((np.c_[f, np.ones(nc), e0] / p[:, None]).astype(np.float64)); Hf.append((np.c_[h, e, h2] / p[:, None]).astype(np.float64)); E.append((c0 * e + h @ C) / p)
    if k % 2 == 1 or k == ns - 1: print(k + 1, round(time.time() - t, 1), np.mean(E) / L, np.mean(E, 0).std() / L / nc ** .5, flush=True); np.savez(out, f=np.concatenate(F), fh=np.concatenate(Hf), e=np.concatenate(E), ch=np.tile(np.arange(nc), len(E)), x=x, L=L, ncl=R.ncl)
