"""Mean-field parameters behind a published 6x48 stripe state: fit6.py <132|126>. Prints -log|overlap| and the 10 parameters of mf.hmf."""
import numpy as np, sys, mf, start
from scipy.optimize import minimize
lat, Z, c, w, u = start.published(int(sys.argv[1])); Q, _ = np.linalg.qr(Z); o = -0.5; L = lat.L
ch = (Q[:L] ** 2).sum(1) + 1 - (Q[L:] ** 2).sum(1); print("density by y", ch.reshape(6, 48).mean(0)[:16].round(3), "x spread", ch.reshape(6, 48).std(0).max())
f = lambda p: -np.linalg.slogdet(Q.T @ mf.orbitals(lat, p, 8, o)[0])[1]
best = min(((f(p), i, p) for i, p in enumerate(np.array([0, 0, 0, a, 0, s * m, 0, .1, .1, .5]) for m in (.3, 1.) for s in (1, -1) for a in (.3, -.3))), key=lambda t: t[0]); print(best)
r = minimize(f, best[2], method="BFGS", options=dict(maxiter=40, eps=1e-4)); print(r.fun, r.x.round(4).tolist())
