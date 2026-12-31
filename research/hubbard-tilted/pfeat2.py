"""samples of the full state psi = psi0 phi, phi = c0 + c.f, features divided by phi: pfeat2.py state.npz out samples chains burn seed. The last feature is the constant, so a new fit can move c0 too."""
import sys, time, numpy as np, ppf, prf, hubbf as H
s, d = ppf.load(sys.argv[1]); out, ns, nc, burn, seed = sys.argv[2], *map(int, sys.argv[3:7]); L = s.geo.L; R = prf.Resp(s); C, c0 = d["coef"], float(d["c0"]); x = H.random_conf(s.geo.lat, nc, s.N // 2, s.N // 2, seed); r = H.seeds(nc, seed); t = time.time(); s.run(x, r, burn=80, ns=0, eloc=False); R.run(C, c0, x, r, burn=burn, ns=0, eloc=False); F, Hf, E, X = [], [], [], []
for k in range(ns):
    R.run(C, c0, x, r, burn=3, ns=0, eloc=False); f, h, e, *_ = R.feat(x); X.append(x.copy()); p = c0 + f @ C; F.append((f / p[:, None]).astype(np.float32)); Hf.append((h / p[:, None]).astype(np.float32)); E.append((c0 * e + h @ C) / p)
    if k % 5 == 4: print(k, round(time.time() - t, 1), np.mean(E) / L, np.mean(E, 0).std() / L / nc ** .5, flush=True)
    np.savez(out, f=np.concatenate(F), fh=np.concatenate(Hf), e=np.concatenate(E), ch=np.tile(np.arange(nc), len(E)), x=x, xs=np.concatenate(X), L=L, ncl=R.ncl) if k % 10 == 9 or k == ns - 1 else None
