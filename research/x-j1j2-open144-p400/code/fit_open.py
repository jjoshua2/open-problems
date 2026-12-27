"""SR fit for open square. python fit_open.py cell out.npz key=value"""
import sys, numpy as np, pair, cells, fit, obcs2, d4
name, out = sys.argv[1:3]; k = dict(q.split("=", 1) for q in sys.argv[3:]); g = lambda n, d: type(d)(k.get(n, d))
L, M, b, J = cells.cell(name); N = L*M
cls, sg = d4.classes_d4(L, M, bool(g("transpose", 1))); K = cls.max()+1
c = pair.Cell(N, b, J, np.zeros((N, N))); x = None
if "start" in k:
    z = np.load(k["start"]); v = fit.project(z["f"], cls, sg, K); x = z["x"] if z["x"].shape[1] == N else None
else:
    f, off = obcs2.fbcs(L, M, False, d=g("d", .5), dxy=g("dxy", .2), stag=g("stag", 0.)); v = fit.project(f, cls, sg, K)
v = v/np.abs(v).max()
print(name, N, "sites", K, "parameters", k, flush=True)
v, x, H = fit.fit(c, cls, sg, v, g("steps", 200), g("S", 2000), g("rate", .05), g("eps", 1e-3), g("chains", 16), g("seed", 0), x, maxt=g("maxt", 1e9), log=g("log", 10))
np.savez(out, f=fit.table(v, cls, sg), x=x, hist=H, name=name)
c.f = fit.table(v, cls, sg); x = np.concatenate([x]*(32//len(x)+1))[:32]; x, o, a, _ = c.run(x, pair.HOST, 99, 100, 100, 2, 0, mode=0)
print("measured E/N %.6f(%.6f)" % tuple(q/N for q in pair.mean_se(o[..., 0])), f"var/N {o[..., 0].var()/N:.4f}", flush=True)
