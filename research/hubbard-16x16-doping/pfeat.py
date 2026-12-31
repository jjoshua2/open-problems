"""features of the paired response: pfeat.py state.npz out samples-per-chain chains [burn]"""
import sys, time, numpy as np, ppf, prf, hubbf as H
s, d = ppf.load(sys.argv[1]); out, ns, nc = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); SEED = int(sys.argv[6]) if len(sys.argv) > 6 else 21; burn = int(sys.argv[5]) if len(sys.argv) > 5 else 60; L = s.geo.L; R = prf.Resp(s); x = H.random_conf(s.geo.lat, nc, s.N // 2, s.N // 2, SEED); r = H.seeds(nc, SEED); s.run(x, r, burn=burn, ns=0, eloc=False); t = time.time()
F, Hf, E, X = [], [], [], []
for k in range(ns): s.run(x, r, burn=3, ns=0, eloc=False); f, h, e, *_ = R.feat(x); X.append(x.copy()); F.append(f.astype(np.float32)); Hf.append(h.astype(np.float32)); E.append(e); print(k, round(time.time() - t, 1), np.mean(E) / L, flush=True)
np.savez(out, f=np.concatenate(F), fh=np.concatenate(Hf), e=np.concatenate(E), ch=np.tile(np.arange(nc), ns), x=x, xs=np.concatenate(X), L=L, ncl=R.ncl)
