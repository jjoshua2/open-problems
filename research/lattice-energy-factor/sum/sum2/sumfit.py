"""Fit the pair amplitudes for the energy of the plain sum (no factor), sampling the sum itself.  Stochastic reconfiguration with averages over past steps (too few samples per step make the state worse); the output is the average of the second half.
python3 sumfit.py state.npz out.npz steps samples_per_chain rate keep eps seconds seed        (32 chains)"""
import sys, time, numpy as np, sum2, signsearch, wide, pair, mixfit
src, out = sys.argv[1:3]; steps, n = int(sys.argv[3]), int(sys.argv[4]); rate, keep, eps, maxt = (float(a) for a in sys.argv[5:9]); seed = int(sys.argv[9])
def orbits(c):
    """classes of pairs that the exact symmetries of f tie together, any lattice; f symmetric"""
    import copies
    A = [g for g in copies.automorphisms(c.N, c.bi, c.bj, c.J) if np.allclose(c.f[np.ix_(g, g)], c.f, atol=1e-5 * np.abs(c.f).max())]; i = np.arange(c.N**2).reshape(c.N, c.N); code = np.min([np.minimum(i[np.ix_(g, g)], i[np.ix_(g, g)].T) for g in A], 0); print(len(A), "exact symmetries of f", flush=True); code[np.abs(c.f) == 0] = c.N**2; u, k = np.unique(code, return_inverse=True); k = k.reshape(c.N, c.N); return np.where(code == c.N**2, -1, k).astype(np.int32)
c, G, x = sum2.load(src); N = c.N; cls = signsearch.cubic(wide.Box(str(np.load(src)["box"]))) if "box" in np.load(src) else orbits(c); K = cls.max() + 1; v = wide.bin_(cls, c.f, K); v /= np.abs(v).max(); one = np.ones(N * N); flat = np.ascontiguousarray(cls.ravel()); x = np.concatenate([x] * 3)[:32]; g = S = None; mass = 0.; hist = []; avg = []; t0 = time.time(); bad = 0
WARM = 8      # steps that only collect averages
def step(it, burn, m):
    global x; c.f = np.ascontiguousarray(v[cls]); sum2.setup(c, G, (0, 0, 1, 0, 0, 1)); x, o, a, xs, _ = sum2.sample(c, x, 1000 * seed + it, burn, m, 1, 0, mode=0); return np.ascontiguousarray(xs.reshape(-1, N)), o[..., 0]
for it in range(steps):
    X, E = step(it, 60 if it == 0 else 5, n); e = E.ravel(); O, size = sum2.slopes(c, cls, X)
    if it == 0 and "check" in sys.argv:
        r, p, e2 = mixfit.mixture(mixfit.versions(c, G, X)); P = np.zeros((len(X), K)); buf = np.empty((len(X), K))
        for k in range(len(G)): Y = np.ascontiguousarray(X[:, G[k]]); pair._l.derivs(N, c.f, K, flat, one, len(X), Y, buf); P += p[:, k, None] * buf
        print("against mixed.cpp and pair.cpp: energies %.1e, slopes %.1e" % (np.nanmedian(np.abs(e - e2)), np.median(np.abs(O - P))), flush=True)
    ok = np.isfinite(O).all(1) & (np.abs(e - np.median(e)) < 25 * np.median(np.abs(e - np.median(e)))) & (size < 100); Y = O[ok] - O[ok].mean(0); d = e[ok] - e[ok].mean(); gi, Si = Y.T @ d / len(d), Y.T @ Y / len(d); g = gi if g is None else keep * g + gi; S = Si if S is None else keep * S + Si; mass = keep * mass + 1; bad += int((~ok).sum())
    s = np.sqrt(np.diag(S) / mass); s = np.where(s > 1e-3 * np.median(s), s, np.inf); A = S / mass / s / s[:, None]; A[np.diag_indices(K)] += eps; dp = -rate * np.linalg.solve(A, g / mass / s) / s; dp *= min(1, .05 / np.abs(dp).max()) * (it >= WARM); v = v + dp; v /= np.abs(v).max(); avg.append(v); hist.append(e.mean() / N)
    if it % 5 == 4: print(f"step {it+1}: last 5 {np.mean(hist[-5:]):.6f}({E.mean(1).std()/N/np.sqrt(32*5):.6f}) change {np.abs(dp).max():.4f} left out {bad} {time.time()-t0:.0f} s", flush=True)
    if time.time() - t0 > maxt: break
v = np.mean(avg[len(avg) // 2:], 0); X, E = step(9999, 60, 400); e, se = pair.mean_se(E / N); z = dict(np.load(src)); z.update(f=v[cls].astype(np.float32), x=x[:16], hist=np.array(hist)); np.savez_compressed(out, **z); print(f"final sum {e:.6f}({se:.6f}) {time.time()-t0:.0f} s")
