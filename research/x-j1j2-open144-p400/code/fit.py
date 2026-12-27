"""Fit the pair function by stochastic reconfiguration.  python fit.py cell out.npz key=value ...
keys: seed steps S rate eps chains sup=2x2 bc=1,1 sym=0 start=file.npz (same cell) stag=0.15 adds staggered order to it (stripe=1: columns, with sup=2x1); sym=2: classes_neel init=dimer|noise maxt"""
import sys, time, numpy as np, pair, opt, cells
def project(f, cls, sg, K): ok = cls >= 0; n = np.bincount(cls[ok], minlength=K); return np.bincount(cls[ok], (f * sg)[ok], K) / n
def table(v, cls, sg): return np.ascontiguousarray(np.where(cls >= 0, v[cls], 0.) * sg)
def seed_f(kind, L, M, c, m=.3, d=.2):
    """starting pair functions: "plaq+" / "plaq-" singlets on the empty plaquettes (horizontal and vertical bonds of equal / opposite sign), "neel" the filled orbitals of a pi-flux sea in a staggered field m"""
    N = L * M; f = np.zeros((N, N)); h = np.zeros((N, N)); ix = lambda x, y: (x % L) * M + y % M
    for x in range(L):
        for y in range(M):
            for dx, dy in ((1, 0), (0, 1)):
                i, j = ix(x, y), ix(x + dx, y + dy); inside = (x % 2 == 0 if dx else y % 2 == 1); w = (1 if inside else d) * (-1 if dy and kind == "plaq-" else 1); f[i, j] = f[j, i] = w; g = (-1)**x if dy else (-1 if x + 1 == L else 1); h[i, j] = h[j, i] = -g
    if kind == "neel": s = np.array([(-1)**(i // M + i % M) for i in range(N)]) * m; U, V = (np.linalg.eigh(h + q * np.diag(s))[1][:, :N // 2] for q in (1, -1)); f = U @ V.T
    return f
def bcs(L, M, ax=1, ay=1, d=1., dxy=.2, mu=0., floor=.05):
    """d-wave pairing on nearest neighbours plus d_xy pairing at distance (2, 2), hopping 1: f(r) = sum_k cos(k r) D_k / (xi_k + E_k).  floor keeps the two points finite where the pairing vanishes inside the sea"""
    kx = 2 * np.pi * (np.arange(L) + (.5 if ax < 0 else 0)) / L; ky = 2 * np.pi * (np.arange(M) + (.5 if ay < 0 else 0)) / M; X, Y = np.meshgrid(kx, ky, indexing="ij"); xi = -2 * (np.cos(X) + np.cos(Y)) - mu; D = 2 * d * (np.cos(X) - np.cos(Y)) + 4 * dxy * np.sin(2 * X) * np.sin(2 * Y); D = np.where(np.abs(D) < floor, floor, D); fk = D / (xi + np.hypot(xi, D)); N = L * M; I = np.arange(N); x, y = I // M, I % M
    return sum(fk[a, b] * np.cos(kx[a] * (x[:, None] - x) + ky[b] * (y[:, None] - y)) for a in range(L) for b in range(M)) / N
def bcs2(L, M, ax=-1, ay=-1, d=1., floor=.05, nn=.1):
    """the same for large J2: hopping and pairing on the diagonals (a pi-flux sea on each of the two sublattices), plus nn times the nearest-neighbour f of bcs"""
    kx = 2 * np.pi * (np.arange(L) + (.5 if ax < 0 else 0)) / L; ky = 2 * np.pi * (np.arange(M) + (.5 if ay < 0 else 0)) / M; X, Y = np.meshgrid(kx, ky, indexing="ij"); xi = -4 * np.cos(X) * np.cos(Y); D = 4 * d * np.sin(X) * np.sin(Y); D = np.where(np.abs(D) < floor, floor, D); fk = D / (xi + np.hypot(xi, D)); N = L * M; I = np.arange(N); x, y = I // M, I % M
    return sum(fk[a, b] * np.cos(kx[a] * (x[:, None] - x) + ky[b] * (y[:, None] - y)) for a in range(L) for b in range(M)) / N + nn * bcs(L, M, ax, ay)
def fit(c, cls, sg, v, steps, S, rate=.05, eps=1e-3, chains=16, seed=0, x=None, burn=100, maxt=1e9, log=10, thin=2):
    N = c.N; K = len(v); T = max(1, S // chains); t0 = time.time(); H = []; av = []; cl = np.ascontiguousarray(cls.ravel()); sr = np.ascontiguousarray(sg.ravel()); c.f = table(v, cls, sg)
    if x is None: x = c.start(chains, seed)
    for it in range(steps):
        c.f = table(v, cls, sg); x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, burn if it == 0 else 3, T, thin, 0); e = o[..., 0].ravel(); X = np.ascontiguousarray(xs.reshape(-1, N)); O = np.empty((len(X), K)); pair._l.derivs(N, c.f, K, cl, sr, len(X), X, O)
        m = np.median(e); ok = np.isfinite(e) & (np.abs(e - m) < 20 * np.median(np.abs(e - m)) + 1e-9) & np.isfinite(O).all(1); dv = opt.sr(O[ok], e[ok], rate, eps); s = np.abs(v).max(); v = v + np.clip(dv, -.1 * s, .1 * s); v /= np.abs(v).max(); H.append(e[ok].mean() / N)
        if it >= steps * .7: av.append(v)
        if it % 10 == 9 and __import__("os").environ.get("CKPT"): np.savez(__import__("os").environ["CKPT"], f=table(v, cls, sg), x=x, hist=H)
        if it % log == log - 1: print(f"  step {it+1}: E/N {np.mean(H[-log:]):.5f}  var/N {e[ok].var()/N:.4f}  acc {a.mean():.3f}  {time.time()-t0:.0f} s", flush=True)
        if time.time() - t0 > maxt: break
    return (np.mean(av, 0) if av else v), x, H
if __name__ == "__main__":
    name, out = sys.argv[1:3]; k = dict(q.split("=", 1) for q in sys.argv[3:]); g = lambda n, d: type(d)(k.get(n, d)); L, M, b, J = cells.cell(name); N = L * M; sup = tuple(map(int, g("sup", "2x2").split("x"))); bc = tuple(map(int, g("bc", "1,1").split(","))); seed = g("seed", 0)
    cls, sg = cells.classes_neel(L, M, *bc) if g("sym", 0) == 2 else cells.classes(L, M, sup, *bc, bool(g("sym", 0))); K = cls.max() + 1; c = pair.Cell(N, b, J, np.zeros((N, N))); r = np.random.default_rng(seed); x = None
    if "start" in k: z = np.load(k["start"]); ep = (-1.)**(np.arange(N) // M + (0 if g("stripe", 0) else np.arange(N) % M)); v = project(z["f"] * (1 + g("stag", 0.) * (ep[:, None] - ep[None])), cls, sg, K); x = z["x"]
    elif g("init", "dimer") == "bcs2": v = project(bcs2(L, M, *bc, g("d", 1.), nn=g("nn", .1)), cls, sg, K); v = v / np.abs(v).max() + g("noise", 0.) * r.standard_normal(K)
    elif g("init", "dimer") == "bcs": v = project(bcs(L, M, *bc, g("d", 1.), g("dxy", .2)), cls, sg, K); v = v / np.abs(v).max() + g("noise", 0.) * r.standard_normal(K)
    elif g("init", "dimer")[:4] in ("plaq", "neel"): v = project(seed_f(k["init"], L, M, c), cls, sg, K); v = v / np.abs(v).max() + g("noise", .02) * r.standard_normal(K)
    else:
        f = np.zeros((N, N)); w = J * r.choice([-1, 1], len(J)) if g("init", "dimer") == "noise" else np.where(J == J.max(), 1., .2 * r.standard_normal(len(J))); f[c.bi, c.bj] = w; f[c.bj, c.bi] = w; v = project(f, cls, sg, K) + g("noise", .05) * r.standard_normal(K)
    print(name, N, "sites", K, "parameters", k, flush=True); v, x, H = fit(c, cls, sg, v / np.abs(v).max(), g("steps", 200), g("S", 2000), g("rate", .05), g("eps", 1e-3), g("chains", 16), seed, x, maxt=g("maxt", 1e9), log=g("log", 10)); np.savez(out, f=table(v, cls, sg), x=x, hist=H, name=name, sup=sup, bc=bc)
    c.f = table(v, cls, sg); x = np.concatenate([x] * (32 // len(x) + 1))[:32]; x, o, a, _ = c.run(x, pair.HOST, 99, 100, 100, 2, 0, mode=0); print("measured E/N %.6f(%.6f)" % tuple(q / N for q in pair.mean_se(o[..., 0])), f"var/N {o[..., 0].var()/N:.4f}", flush=True)
