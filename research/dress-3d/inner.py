"""Which inner state should carry the factor?  Forecast gains for one front state with factors built from other states that share its zeros.
python inner.py front.npz electrons rs tau draws   inner states: the front itself, and pair terms only (three-electron terms removed, pair terms refitted at fixed zeros)"""
import json, sys, time, numpy as np, fn3, opt3, vmc3, dress3
path, N, rs, tau, draws = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]); g = fn3.Gas(N, rs); z = np.load(path); P = {k: z[k] for k in fn3.KEYS}; plain = {k: (0 * v if k in ("fv", "ft") else v) for k, v in P.items()}; t0 = time.time()
plain, x, h = opt3.run(g, plain, ("u", "p", "ps"), 8, g.sample(plain, z["x"], 5, 20, 1, 10, tau)[0][:, -1], tau, 900, draws=48, log=8); np.savez(path[:-4] + "_inner.npz", x=x, **plain)
xs, a = g.sample(P, z["x"], 41, 20, draws, 20, tau); e = g.ev(P, xs)["E"]; C = len(e); print("front E %.1f +- %.1f" % vmc3.mean_se(e))
for nm, Q in (("front itself", P), ("pair terms only", plain)):
    base = dress3.settings(g.ev(Q, xs, fn3.js.A0))
    for S in (0., .15 / (4 * g.K)):
        A, G = g.factor(Q, [S, *base], xs, 6)[:2]; A = A - A.mean(); t = (A * (e - e.mean())).mean() / (g.K * G.mean()); w = np.exp(-2 * t * A); q = e + t * t * g.K * G; print(nm, "S %.1e t %.2e gain %.1f +- %.1f" % (S, t, *vmc3.jack(lambda i: (w[i] * q[i]).sum() / w[i].sum() - e[i].mean(), C)), "corr %.2f" % np.corrcoef(A.ravel(), e.ravel())[0, 1], "[%.0fs]" % (time.time() - t0), flush=True)
