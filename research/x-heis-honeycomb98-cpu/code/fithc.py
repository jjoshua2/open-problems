"""Fit the honeycomb pair function by stochastic reconfiguration.  python fithc.py out.npz key=value
keys: sym=ts seed steps S rate eps chains start=file delta=0.3 (staggered field of the Fermi-sea start) noise maxt"""
import sys, time, numpy as np, pair, opt, hc
k = dict(q.split("=", 1) for q in sys.argv[2:]); g = lambda n, d: type(d)(k.get(n, d))
sym = g("sym", "ts"); seed = g("seed", 0); out = sys.argv[1]
cls, sg = hc.classes(sym); K = cls.max() + 1
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, np.zeros((hc.N, hc.N))); r = np.random.default_rng(seed); x = None
if "start" in k:
    z = np.load(k["start"]); v = hc.project(z["f"], cls, sg); x = z["x"] if z["x"].shape[1] == hc.N else None
else:
    v = hc.project(hc.fermi(g("delta", 0.3), marshall=False), cls, sg)
v = v / np.abs(v).max(); v = v + g("noise", 0.0) * r.standard_normal(K)
steps, S, chains = g("steps", 200), g("S", 2000), g("chains", 16); rate, eps = g("rate", .05), g("eps", 1e-3); maxt = g("maxt", 1e9)
print("honeycomb 7x7 J2=0.2", K, "parameters", k, flush=True)
T = max(1, S // chains); t0 = time.time(); H = []; av = []; cl = np.ascontiguousarray(cls.ravel()); sr = np.ascontiguousarray(sg.ravel())
if x is None: x = c.start(chains, seed)
for it in range(steps):
    c.f = hc.table(v, cls, sg); x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, 100 if it == 0 else 3, T, 2, 0); e = o[..., 0].ravel(); X = np.ascontiguousarray(xs.reshape(-1, hc.N)); O = np.empty((len(X), K))
    pair._l.derivs(hc.N, c.f, K, cl, sr, len(X), X, O)
    m = np.median(e); ok = np.isfinite(e) & (np.abs(e - m) < 20 * np.median(np.abs(e - m)) + 1e-9) & np.isfinite(O).all(1)
    dv = opt.sr(O[ok], e[ok], rate, eps); s = np.abs(v).max(); v = v + np.clip(dv, -.1 * s, .1 * s); v /= np.abs(v).max(); H.append(e[ok].mean() / hc.N)
    if it >= steps * .7: av.append(v)
    if it % 10 == 9: print(f"  step {it+1}: E/N {np.mean(H[-10:]):.5f}  var/N {e[ok].var()/hc.N:.4f}  acc {a.mean():.3f}  {time.time()-t0:.0f} s", flush=True)
    if it % 20 == 19: np.savez(out + ".ckpt.npz", f=hc.table(v, cls, sg), x=x, hist=H, v=v, step=it)
    if time.time() - t0 > maxt: break
v = np.mean(av, 0) if av else v
np.savez(out, f=hc.table(v, cls, sg), x=x, hist=H, name="hc-7x7-0.2", sym=sym)
c.f = hc.table(v, cls, sg); x = np.concatenate([x] * (32 // len(x) + 1))[:32]; x, o, a, _ = c.run(x, pair.HOST, 99, 100, 100, 2, 0, mode=0)
print("measured E/N %.6f(%.6f)" % tuple(q / hc.N for q in pair.mean_se(o[..., 0])), f"var/N {o[..., 0].var()/hc.N:.4f}", flush=True)
