import numpy as np, hubbf as H, mf, sys
from scipy.optimize import minimize
D = "/home/claude/ext/qmbl-hubbard-6x48/u8-nf132/"; lat, Z, c, w, u = H.load_6x48(D + "stripes/record_6x48_U8_N132.npz"); Q, R = np.linalg.qr(Z); o = -0.5
f = lambda p: -np.linalg.slogdet(Q.T @ mf.orbitals(lat, p, 8, o)[0])[1]
best = None
for m in (.3, .6, 1.):
  for s in (1, -1):
    for a in (.3, 0, -.3):
      p = np.array([0, 0, 0, a, 0, s * m, 0, .1, .1, .5]); v = f(p)
      if best is None or v < best[0]: best = (v, p)
print(best)
r = minimize(f, best[1], method="BFGS", options=dict(maxiter=25, eps=1e-4)); print(r.fun, r.x.round(4))
r = minimize(f, r.x, method="Powell", options=dict(maxfev=500, xtol=1e-3, ftol=1e-6)); print(r.fun, r.x.round(4)); np.savez("/tmp/fit6.npz", p=r.x, o=o)
