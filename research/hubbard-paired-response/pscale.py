"""One number for the carried response, psi = psi0 (k + c.f): pscale.py state.npz out.npz chains samples burn seed. Prints the energy without response, the best k and the reweighted energy."""
import sys, time, numpy as np, ppf, prf, hubbf as H
s, d = ppf.load(sys.argv[1]); nc, ns, burn, seed = map(int, sys.argv[3:7]); L = s.geo.L; R = prf.Resp(s); C = d["coef"]; x = H.random_conf(s.geo.lat, nc, s.N // 2, s.N // 2, seed); r = H.seeds(nc, seed); t = time.time(); s.run(x, r, burn=burn, ns=0, eloc=False); Q, HQ, E = [], [], []
for k in range(ns):
    s.run(x, r, burn=3, ns=0, eloc=False); f, h, e, *_ = R.feat(x); Q.append(f @ C); HQ.append(h @ C); E.append(e)
q, hq, e = map(np.array, (Q, HQ, E)); np.savez(sys.argv[2][:-4] + "_q.npz", q=q, hq=hq, e=e, x=x)
def energy(k, w=None): p = k + q; W = (np.ones(nc) if w is None else w); return ((p * (k * e + hq)).sum(0) @ W) / ((p ** 2).sum(0) @ W) / L
ks = np.linspace(-q.mean() - 6 * q.std(), -q.mean() + 6 * q.std(), 2001); ks = ks[abs(ks + q.mean()) > 1.0 * q.std()]; best = lambda w=None: ks[np.argmin([energy(k, w) for k in ks])]; k = best(); g = np.random.default_rng(0); b = []
for _ in range(60): w = np.bincount(g.integers(0, nc, nc), minlength=nc).astype(float); kb = best(w); b.append((kb, energy(k, w) - (e.sum(0) @ w) / w.sum() / ns / L))
b = np.array(b); print(f"{sys.argv[1]} E0 {e.mean() / L:.5f} +- {e.mean(0).std() / L / nc ** .5:.5f} old c0 {float(d['c0']):.3f} k {k:.3f} +- {b[:, 0].std():.3f} (k + mean q {k + q.mean():.3f}, spread q {q.std():.3f}) gain {energy(k) - e.mean() / L:.5f} +- {b[:, 1].std():.5f}", f"{time.time() - t:.0f}s", flush=True); s.save(sys.argv[2], coef=C, c0=k, x=x, it=0)
