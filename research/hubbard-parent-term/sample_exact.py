"""samples of psi1 = psi0 (c0 + C.f) with the whole own energy of psi0 as a term, exact sums: sample_exact.py state.npz out.npz minutes chains burn seed; output in the format of pfitw.py"""
import sys, time, ctypes, os, numpy as np; sys.path.insert(0, "/tmp/w2"); import ppf, prf, hubbf as H
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libpsq.so")); P = H.P
s, d = ppf.load(sys.argv[1]); out, mins, nc, burn, seed = sys.argv[2], float(sys.argv[3]), *map(int, sys.argv[4:7]); L = s.geo.L; R = prf.Resp(s); C, c0 = d["coef"], float(d["c0"])
x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy(); r = H.seeds(nc, seed); t = time.time(); R.run(C, c0, x, r, burn=burn, ns=0, eloc=False); F, Hf, E = [], [], []; p = s.b.pars()
while time.time() - t < 60 * mins:
    R.run(C, c0, x, r, burn=3, ns=0, eloc=False); f, h, e, *_ = R.feat(x); X = np.ascontiguousarray(x, np.int8); g, h2 = np.zeros((2, nc)); lib.psquare(ctypes.byref(p), P(s.F), nc, P(X), P(g), P(h2)); assert abs(g - e).max() < 1e-6 * L; a = c0 + f @ C
    F.append(np.c_[f, np.ones(nc), g] / a[:, None]); Hf.append(np.c_[h, e, h2] / a[:, None]); E.append((c0 * e + h @ C) / a); print(len(E), round(time.time() - t, 1), np.mean(E) / L, flush=True)
    np.savez(out + ".tmp.npz", f=np.concatenate(F), fh=np.concatenate(Hf), e=np.concatenate(E), ch=np.tile(np.arange(nc), len(E)), L=L, ncl=R.ncl, x=x); os.replace(out + ".tmp.npz", out)
