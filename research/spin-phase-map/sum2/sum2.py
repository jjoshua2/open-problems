"""Sum of the versions of a pair state with a second-order factor of the sum's own local energy (sum.cpp): sampling, tuning, energy.
python3 sum2.py test                                          exact check on a 10-site ring
python3 sum2.py tune state.npz samples out.json [t s]          choose t, s, q, m, k from stored tables (samples per chain; 32 chains) and forecast the energy
python3 sum2.py run state.npz numbers.json samples seed burn [out.json]      direct energy, half of the chains from stored configurations and half from random ones"""
import ctypes, itertools, json, os, sys, time, numpy as np
from numpy.ctypeslib import ndpointer as nd
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..")); import wide, pair, second as tuning
I = ctypes.c_int; D = ctypes.c_double; ip = nd(np.int32, flags="C"); dp = nd(float, flags="C"); vp = ctypes.c_void_p; _s = ctypes.CDLL(here + "/libsum.so")
_s.setup.argtypes = [I, I, ip, ip, dp, dp, dp, I, ip]; _s.table.argtypes = [I, ip, dp]; _s.slopes.argtypes = [I, ip, I, ip, dp, dp]; _s.sample.argtypes = [I, D, D, I, ctypes.c_long, I, I, I, I, ip, dp, ip, dp, vp]
def setup(c, G, tw): _s.setup(c.N, len(c.bi), c.bi, c.bj, c.J, c.f, np.array(tw, float), len(G), np.ascontiguousarray(G, np.int32))      # tw = t, m, q, s, w, k
def table(c, X): X = np.ascontiguousarray(X, np.int32); o = np.empty((len(X), len(c.bi) + 1, 4)); _s.table(len(X), X, o); return o
def slopes(c, cls, X): X = np.ascontiguousarray(X, np.int32); K = int(cls.max()) + 1; O = np.empty((len(X), K)); z = np.empty(len(X)); _s.slopes(K, np.ascontiguousarray(cls, np.int32).ravel(), len(X), X, O, z); return O, z
def sample(c, x, seed, burn, count, thin, every=1, mode=1, t1=.2, guide=0., tab=False):
    x = np.array(x, np.int32); C = len(x); o = np.empty((C, count, 5)); xs = np.empty((C, count, c.N), np.int32); a = np.empty(C); T = np.empty((C, count, len(c.bi) + 1, 4)) if tab else None; _s.sample(mode, t1, guide, C, seed, burn, count, thin, every, x, o, xs, a, T.ctypes.data if tab else None); return x, o, a, xs, T
def load(p): z = np.load(p); B = wide.Box(str(z["box"])); return pair.Cell(B.N, B.b, 1., np.ascontiguousarray(z["f"].astype(float))), z["versions"].astype(np.int32), z["x"].astype(np.int32)
def factor(E, R, W, t, m, q, s, w, k): u = E - m; v = W - w; a = 1 / (1 + (R / q)**2 + (v / k)**2); s = s / (1 + 1e-10 * (R / q)**2); return np.exp(np.minimum(300, a * (-t * u + s * v))) * (1 + (1 - a) * (-t * u + s * (v + u * u)))
def logpsi(X): X = np.ascontiguousarray(X, np.int8); re, im = np.empty(len(X)), np.empty(len(X)); P = lambda a: a.ctypes.data_as(vp); _s.logpsi(P(X), len(X), X.shape[1], P(re), P(im)); return re, im
def test():
    """10-site ring with extra bonds: every configuration listed, amplitudes from plain determinants, H as a matrix"""
    N = 10; r = np.random.default_rng(3); b = [(i, (i + 1) % N) for i in range(N)] + [(i, (i + 2) % N) for i in range(N)]; f = r.standard_normal((N, N)); f = f + f.T; np.fill_diagonal(f, 0); c = pair.Cell(N, b, 1., f); G = np.array([[(s * i + t) % N for i in range(N)] for s in (1, -1) for t in (0, 5, 2)], np.int32)
    st = [np.array([1 if i in u else -1 for i in range(N)], np.int32) for u in itertools.combinations(range(N), N // 2)]; ix = {tuple(q): k for k, q in enumerate(st)}
    phi = lambda q: (-1)**int(np.nonzero(q > 0)[0].sum()) * np.linalg.det(f[np.ix_(np.nonzero(q > 0)[0], np.nonzero(q < 0)[0])]); one = np.array([phi(q) for q in st]); H = np.zeros((len(st),) * 2); off = []
    for k, q in enumerate(st):
        for i, j in b:
            H[k, k] += .25 * q[i] * q[j]
            if q[i] != q[j]: y = q.copy(); y[i], y[j] = q[j], q[i]; H[k, ix[tuple(y)]] += .5; off.append((k, ix[tuple(y)]))
    V = np.array([[one[ix[tuple(q[g])]] for g in G] for q in st]); Psi = V.sum(1); E = (H @ Psi) / Psi; W = (H @ (H @ Psi)) / Psi - E * E; r1 = np.zeros(len(st))
    for k, l in off: r1[k] += (.5 * one[l] / one[k])**2
    Rg = np.array([[r1[ix[tuple(q[g])]] for g in G] for q in st]); R = (V**2 * Rg).sum(1) / (V**2).sum(1) * (np.abs(V).sum(1) / Psi)**2
    tw = (.3, -3., float(np.median(R)), .05, float(np.median(W)), 4 * float(np.median(np.abs(W - np.median(W))))); full = Psi * factor(E, R, W, *tw); setup(c, G, tw); X = np.array(st); T = table(c, X); ok = np.abs(Psi) > 1e-6 * np.abs(Psi).max(); rel = lambda a, z: np.abs(a[ok] / z[ok] - 1).max()
    print("from scratch, all %d configurations: E %.1e R %.1e W %.1e" % (len(st), rel(T[:, -1, 0], E), rel(T[:, -1, 1], R), rel(T[:, -1, 2], W))); re, im = logpsi(X[r.permutation(len(X))[:8]] if 0 else X); lg = np.log(np.abs(full)); d = re - lg; sg = np.cos(im) * np.sign(full); print("log|Psi| up to a constant %.1e, sign %s" % (np.ptp(d[ok]), bool(np.ptp(sg[ok]) < 1e-9)))
    for name, w, mode, guide in (("no factor", Psi, 0, 0.), ("second order", full, 1, 0.)):
        ex = w @ H @ w / (w @ w); x, o, _, xs, _ = sample(c, c.start(64, 1), 5, 200, 2000, 3, mode=mode, guide=guide); k = np.array([ix[tuple(y)] for y in xs.reshape(-1, N)]); y = o.reshape(-1, 5); p = w**2 / (w @ w); n = np.bincount(k, minlength=len(st)) / len(k)
        if not mode: y[:, 4] = y[:, 0]
        e = pair.mean_se(y[:, 4].reshape(64, -1)); z = np.abs(w[k]) > 1e-6 * np.abs(w).max(); print(name, "exact %.5f sampled %.5f(%.5f)" % (ex, *e), "| local energy per configuration %.1e, largest error in a probability %.1e" % (np.abs(y[z, 4] / ((H @ w) / w)[k][z] - 1).max(), np.abs(n - p).max()))
if __name__ == "__main__":
    if sys.argv[1] == "test": test(); sys.exit()
    c, G, x = load(sys.argv[2]); N = c.N; t0 = time.time(); x = np.concatenate([x] * (32 // len(x) + 1))[:32]; f = lambda e: "%.6f(%.6f)" % pair.mean_se(e / N)
    if sys.argv[1] == "tune":
        n, out = int(sys.argv[3]), sys.argv[4]; t, s = (float(v) for v in sys.argv[5:7]) if len(sys.argv) > 5 else (.4, .03); setup(c, G, (0, 0, 1, 0, 0, 1)); x, o, *_ = sample(c, x, 1, 80, 100, 2, 0, mode=0); m = o[..., 0].mean(); q = 1.5 * float(np.median(o[..., 1])); w = float(np.median(o[..., 2])); k = 4 * float(np.median(np.abs(o[..., 2] - w))); print("sum without factor", f(o[..., 0]), "q %.1f w %.2f k %.2f" % (q, w, k), f"{time.time() - t0:.0f} s", flush=True)
        g = .5; tw = [t, m, q, s, w, k]; setup(c, G, tw); x, o, a, xs, T = sample(c, x, 2, 20, n, 2, tab=True, guide=g); X = xs.reshape(-1, N); T = T.reshape(len(X), -1, 4); print(len(X), "samples, acceptance %.3f" % a.mean(), f"{time.time() - t0:.0f} s", flush=True); np.savez(out.replace(".json", ".tab.npz"), T=T.astype(np.float64), X=X.astype(np.int8), tw=np.array(tw + [g])); z = [t, m, q, s, w, .2, g, k]
        one = tuning.tune(c, T, X, z, 32, start=[.2, m, np.log(q), 0., np.log(k)], free=(0,)); r = tuning.tune(c, T, X, z, 32, free=(0, 2, 3)); print("first order %.6f(%.6f)" % one[1:3], "| second order %.6f(%.6f), effective share %.3f" % r[1:], np.round(r[0], 4), f"{time.time() - t0:.0f} s"); json.dump(dict(zip(("t", "m", "q", "s", "w", "_", "__", "k"), map(float, r[0])), first=float(one[1]), first_se=float(one[2]), forecast=float(r[1]), se=float(r[2])), open(out, "w"), indent=1)
    if sys.argv[1] == "run":
        r = json.load(open(sys.argv[3])); n, seed, burn = map(int, sys.argv[4:7]); tw = [r[k] for k in ("t", "m", "q", "s", "w", "k")]; setup(c, G, (0, 0, 1, 0, 0, 1)); x = np.concatenate([x[:16], c.start(16, seed)]); x, *_ = sample(c, x, 500 + seed, 300, 1, 1, 0, mode=0); setup(c, G, tw); x, o, a, *_ = sample(c, x, seed, burn, n, 2); e = o[..., 4]; E, se = pair.mean_se(e / N)
        d = dict(state=sys.argv[2], numbers=tw, energy=E, se=se, stored=f(e[:16]), random=f(e[16:]), quarters=[round(float(k.mean() / N), 6) for k in np.array_split(e, 4, axis=1)], var_per_site=float(e.var() / N), acceptance=float(a.mean()), samples=e.size, seed=seed, seconds=round(time.time() - t0)); print(json.dumps(d))
        if len(sys.argv) > 7: json.dump(d, open(sys.argv[7], "w"), indent=1)
