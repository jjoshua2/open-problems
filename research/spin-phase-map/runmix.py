"""Sample a mixture of versions directly, with or without the factor of its own local energy.
python3 runmix.py state.npz t samples seed [out.json]   (32 chains; m, q from a run without the factor, q = 1.5 x median R)      python3 runmix.py test"""
import sys, json, time, itertools, numpy as np, wide, pair, mixfit
from mixfit import _m, I, ip, dp
_m.runmix.argtypes = [I, I, ip, ip, dp, dp, I, ip, dp, I, mixfit.ctypes.c_long, I, I, I, I, ip, dp, ip, dp]
def run(c, G, x, tw, seed, burn, count, thin, full=1):
    x = np.array(x, np.int32); C = len(x); o = np.empty((C, count, 4)); a = np.empty(C); xs = np.empty((C, count, c.N), np.int32); _m.runmix(c.N, len(c.bi), c.bi, c.bj, c.J, c.f, len(G), np.ascontiguousarray(G, np.int32), np.array(tw, float), C, seed, burn, count, thin, full, x, o, xs, a); return x, o, a, xs
def test():
    """10-site ring with extra bonds: every configuration listed, amplitudes from plain determinants, H as a matrix"""
    N = 10; r = np.random.default_rng(3); b = [(i, (i + 1) % N) for i in range(N)] + [(i, (i + 2) % N) for i in range(N)]; f = r.standard_normal((N, N)); f = f + f.T; np.fill_diagonal(f, 0); c = pair.Cell(N, b, 1., f); G = np.array([[(s * i + t) % N for i in range(N)] for s in (1, -1) for t in (0, 5, 2)], np.int32)
    st = [np.array([1 if i in u else -1 for i in range(N)], np.int32) for u in itertools.combinations(range(N), N // 2)]; ix = {tuple(q): k for k, q in enumerate(st)}
    phi = lambda q: (-1)**int(np.nonzero(q > 0)[0].sum()) * np.linalg.det(f[np.ix_(np.nonzero(q > 0)[0], np.nonzero(q < 0)[0])]); one = np.array([phi(q) for q in st]); H = np.zeros((len(st),) * 2)
    for k, q in enumerate(st):
        for i, j in b:
            H[k, k] += .25 * q[i] * q[j]
            if q[i] != q[j]: y = q.copy(); y[i], y[j] = q[j], q[i]; H[k, ix[tuple(y)]] += .5
    V = np.array([[phi(q[g]) for g in G] for q in st]); Psi = V.sum(1); Eg = np.array([[(H[ix[tuple(q[g])]] @ one) / one[ix[tuple(q[g])]] for g in G] for q in st]); E = (H @ Psi) / Psi
    Rg = np.array([[sum((.5 * one[ix[tuple(y)]] / phi(q[g]))**2 for i, j in b if q[g][i] != q[g][j] for y in [np.where(np.arange(N) == i, q[g][j], np.where(np.arange(N) == j, q[g][i], q[g]))]) for g in G] for q in st]); R = (V**2 * Rg).sum(1) / (V**2).sum(1) * (np.abs(V).sum(1) / Psi)**2
    print("local energy of the mixture = joined energies of the versions: %.1e" % np.abs((V * Eg).sum(1) / Psi - E)[np.abs(Psi) > 1e-9].max()); m, q, t = -3., float(np.median(R)), .3; u = E - m; a = 1 / (1 + (R / q)**2); F = np.exp(-t * a * u) * (1 - t * (1 - a) * u)
    for name, tw, W in (("no factor", (0, m, q, 2), Psi), ("factor", (t, m, q, 2), Psi * F)):
        ex = W @ H @ W / (W @ W); x, o, _, xs = run(c, G, c.start(64, 1), tw, 5, 200, 2000, 3); k = np.array([ix[tuple(y)] for y in xs.reshape(-1, N)]); y = o.reshape(-1, 4); e = pair.mean_se(o[..., 3]); ok = np.abs(W[k]) > 1e-6 * np.abs(W).max(); print(name, "exact %.5f sampled %.5f(%.5f)" % (ex, *e), "| per configuration: E %.1e R %.1e local energy %.1e" % tuple(np.abs(v[ok] / z[ok] - 1).max() for v, z in ((y[:, 0], E[k]), (y[:, 1], R[k]), (y[:, 3], ((H @ W) / W)[k]))))
if __name__ == "__main__":
    if sys.argv[1] == "test": test(); sys.exit()
    p, t, T, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); z = np.load(p); B = wide.Box(str(z["box"])); N = B.N; c = pair.Cell(N, B.b, 1., np.ascontiguousarray(z["f"].astype(float))); G = z["versions"] if "versions" in z else mixfit.group(B, c, z["x"][:16]); t0 = time.time()
    x = np.concatenate([z["x"]] * 4)[:32]; x, o, _, _ = run(c, G, x, (0, 0, 1, 2), seed, 40, 40, 2, 0); m, s = pair.mean_se(o[..., 0]); q = 1.5 * float(np.median(o[..., 1])); x, o, a, _ = run(c, G, x, (t, m, q, 2), seed + 1, 60, T, 2); e, se = pair.mean_se(o[..., 3])
    r = dict(state=p, sites=N, versions=len(G), t=t, m=float(m), q=q, mixture=m / N, mixture_se=s / N, direct=e / N, direct_se=se / N, quarters=[round(float(k.mean() / N), 6) for k in np.array_split(o[..., 3], 4, axis=1)], samples=int(o[..., 3].size), acc=float(a.mean()), seed=seed); print(json.dumps(r), f"{time.time() - t0:.0f} s", flush=True)
    if len(sys.argv) > 5: json.dump(r, open(sys.argv[5], "w"), indent=1)
