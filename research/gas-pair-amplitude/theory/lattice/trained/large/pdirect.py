"""direct samples of psi2 = psi0 (c0 + C.f + ce H psi0 / psi0): pdirect.py state.npz out samples chains burn seed. Saves the same arrays as pfeath.py, divided by phi2, so that a new fit can follow."""
import sys, time, numpy as np, ppf, prf, factor, hubbf as H
s, d = ppf.load(sys.argv[1]); out, ns, nc, burn, seed = sys.argv[2], *map(int, sys.argv[3:7]); L = s.geo.L; R = prf.Resp(s); C, c0, ce = d["coef"], float(d["c0"]), float(d["ce"]); m1 = c0 + ce * float(d["Ep"])
def phi(x): f, *_ = R.feat(x, h=False); e0 = s.evaluate(x)[0]; a = f @ C; return m1 + a, c0 + a + ce * e0       # psi1' (parent energy at its mean) and psi2, over psi0
x = H.random_conf(s.geo.lat, nc, s.N // 2, s.N // 2, seed); r = H.seeds(nc, seed); g = np.random.default_rng(seed); t = time.time(); s.run(x, r, burn=60, ns=0, eloc=False); R.run(C, m1, x, r, burn=30, ns=0, eloc=False); p1, p2 = phi(x); w = (p2 / p1) ** 2; F, Hf, E, acc = [], [], [], []
def go(k):
    global x, w
    for _ in range(k): y = x.copy(); R.run(C, m1, y, r, burn=3, ns=0, eloc=False); a, b = phi(y); v = (b / a) ** 2; ok = g.random(nc) * w < v; x = np.where(ok[:, None], y, x).astype(np.int8); w = np.where(ok, v, w); acc.append(ok.mean())
go(burn); print('burn-in %.0f s, accepted %.2f' % (time.time() - t, np.mean(acc)), flush=True)
for k in range(ns):
    go(2); f, h, e, *_ = R.feat(x); e0, _, dg, mv = factor.table(s, x); h2 = np.array([dg[i] * e0[i] + mv[i][0] @ mv[i][1] for i in range(nc)]); p = c0 + f @ C + ce * e0
    F.append((np.c_[f, np.ones(nc), e0] / p[:, None])); Hf.append((np.c_[h, e, h2] / p[:, None])); E.append((c0 * e + h @ C + ce * h2) / p)
    if k % 2 == 1 or k == ns - 1: print(k + 1, '%.0f s  E %.6f +- %.6f  var/L %.4f  accepted %.2f' % (time.time() - t, np.mean(E) / L, np.mean(E, 0).std(ddof=1) / L / nc ** .5, np.var(E) / L, np.mean(acc)), flush=True); np.savez(out, f=np.concatenate(F), fh=np.concatenate(Hf), e=np.concatenate(E), ch=np.tile(np.arange(nc), len(E)), x=x, L=L, ncl=R.ncl)
