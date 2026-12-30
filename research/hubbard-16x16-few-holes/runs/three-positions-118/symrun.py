"""own sampling of the summed state (weights 1, sqrt 2, 1): symrun.py out.npz seed chains per burn start(parent|random).  resumable, blocks of 4 a chain"""
import sys, os, time, ctypes, numpy as np
sys.path.insert(0, "/home/claude/cs"); import hubbf as H, pbf, resplib as Q, fast
C, D, P = ctypes.c_int, ctypes.c_double, H.P; lib = ctypes.CDLL("/home/claude/sh/libsym.so")
out, seed, nc, per, burn, how = sys.argv[1], *map(int, sys.argv[2:6]), sys.argv[6]
st, d = pbf.load("/home/claude/cs/r/fB118.npz"); co, c0 = np.ascontiguousarray(d["coef"], np.float64), float(d["c0"]); g = st.geo; L = g.L; R = Q.Resp(st, single=False); W = np.r_[np.sqrt([1., 2, 1]), np.ones(13)]; lib.sweights(C(16), P(W))
mp = np.ascontiguousarray([g.lat.x * g.ly + (g.lat.y + b) % g.ly for b in range(3)], np.int32)
def srun(x, r, burn=0, ns=1, thin=3, eloc=True):
    oe = np.zeros((ns, nc)) if eloc else None; ol = np.empty((ns, nc)); info = np.zeros(2); oc = np.empty((ns, nc, L), np.int8); ow = np.empty((ns, nc, 3)); lib.srun(ctypes.byref(R.p), P(co), D(c0), C(3), P(mp), C(nc), P(x), P(r), C(burn), C(ns), C(thin), D(.3), C(150), P(oc), P(oe), P(ol), P(ow), P(info)); return oe, ol, ow, info
if os.path.exists(out): z = np.load(out); x, r, E, lp, b0 = z["x"], z["r"], z["E"], z["lp"], int(z["b0"])
else:
    r = H.seeds(nc, seed); E = lp = np.empty((nc, 0)); b0 = 0
    if how == "random": x = H.random_conf(g.lat, nc, *st.N, seed); st.run(x, r, seeded=False, burn=200, single=True, eloc=False)
    else: x = np.load("/home/claude/sh/scr1.npz")["x"][:nc].copy()
def save(): np.savez(out + ".tmp.npz", x=x, r=r, E=E, lp=lp, b0=b0); os.replace(out + ".tmp.npz", out)
while b0 < burn: t = time.time(); _, l, _, i = srun(x, r, burn=9, ns=1, thin=1, eloc=False); b0 += 10; save(); print(f"burn {b0} logpsi {l.mean():.3f} acc {i[0]:.3f} drift {i[1]:.0e} {time.time()-t:.0f}s", flush=True)
rh = lambda a: (lambda n, h: np.sqrt((n - 1) / n + h.mean(1).var(ddof=1) / h.var(1, ddof=1).mean()))(a.shape[1] // 2, np.concatenate([a[:, :a.shape[1] // 2], a[:, a.shape[1] // 2:2 * (a.shape[1] // 2)]]))
while E.shape[1] < per:
    t = time.time(); oe, ol, ow, i = srun(x, r, ns=4); E = np.concatenate([E, oe.T], 1); lp = np.concatenate([lp, ol.T], 1); save(); m = E.mean(1); n = E.shape[1]
    print(f"{E.size} E/site {E.mean()/L:.6f} +- {m.std(ddof=1)/nc**.5/L:.6f} var {E.var()/L:.4f} R-hat {rh(E):.4f} logpsi {rh(lp):.4f} halves {(E[:, n//2:].mean()-E[:, :n//2].mean())/L:+.6f} acc {i[0]:.3f} drift {i[1]:.0e} weights {np.round(ow.mean((0,1)),2)} {oe.size/(time.time()-t):.1f}/s", flush=True)
