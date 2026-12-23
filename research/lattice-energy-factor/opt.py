"""Fit the pair function f of a projected pair state by stochastic reconfiguration, with f constant along the cell's translations (or those of a supercell).
python opt.py kind extent supercell seed steps samples out.npz [start.npz]      e.g.  python opt.py pyrochlore 2x2x4 1x1x1 0 200 4000 p64.npz"""
import itertools, sys, time, numpy as np, pair
GEOM = {  # Bravais vectors, basis, nearest-neighbour distance: the verifier's conventions (qrec_verify/hamiltonians.py, FRUSTRATED)
    "kagome": (((1., 0.), (.5, 3**.5 / 2)), ((.5, 0.), (.25, 3**.5 / 4), (.75, 3**.5 / 4)), .5),
    "pyrochlore": (((0., .5, .5), (.5, 0., .5), (.5, .5, 0.)), ((0., 0., 0.), (0., .25, .25), (.25, 0., .25), (.25, .25, 0.)), 2**.5 / 4),
    "pyrochlore-cubic": (((1., 0., 0.), (0., 1., 0.), (0., 0., 1.)), tuple(tuple(a + b for a, b in zip(f, t)) for f in ((0., 0., 0.), (0., .5, .5), (.5, 0., .5), (.5, .5, 0.)) for t in ((0., 0., 0.), (0., .25, .25), (.25, 0., .25), (.25, .25, 0.))), 2**.5 / 4),
    "shuriken": (((1., 0.), (0., 1.)), ((-.25, -.25), (-.25, .25), (.25, .25), (.25, -.25), (0., -.5), (.5, 0.)), 2**.5 / 4)}
def cluster(kind, ext):
    """Site order: cells lexicographic, basis inner.  Returns N, bonds, cells, sites per cell"""
    A, T, d = GEOM[kind]; A = np.array(A); T = np.array(T); cells = list(itertools.product(*map(range, ext))); pos = np.array([np.array(c) @ A + t for c in cells for t in T]); nb = len(T); N = len(pos); hit = np.zeros((N, N), int)
    for k in itertools.product((-1, 0, 1), repeat=len(ext)): hit += abs(np.linalg.norm(pos[None] - pos[:, None] + np.array(k) * np.array(ext) @ A, axis=-1) - d) < 1e-9
    bonds = [(i, j) for i in range(N) for j in range(i + 1, N) if hit[i, j]]
    if kind == "shuriken": bonds += [(c * nb + a, c * nb + b) for c in range(len(cells)) for a, b in ((0, 1), (1, 2), (2, 3), (0, 3))]
    if hit.max() > 1: raise ValueError("cluster too small")
    return N, sorted(bonds), cells, nb
def classes(cells, ext, nb, sup, symmetric=True):
    """cls[i, j]: pairs related by a translation of the supercell (and by i <-> j) share a number"""
    N = len(cells) * nb; ix = {c: k for k, c in enumerate(cells)}; C = np.array(cells); cls = -np.ones((N, N), np.int64); tr = []
    for t in itertools.product(*(range(0, e, s) for e, s in zip(ext, sup))): p = np.array([ix[tuple((c + np.array(t)) % ext)] for c in C]); tr.append((p[:, None] * nb + np.arange(nb)).ravel())
    code = np.min([p[:, None] * N + p[None] for p in tr], 0)
    if symmetric: code = np.minimum(code, np.min([p[None] * N + p[:, None] for p in tr], 0))
    return np.unique(code, return_inverse=True)[1].reshape(N, N).astype(np.int32)
def sr(O, e, rate, eps):
    """natural-gradient step from samples: O (S x K) derivatives, e local energies"""
    S = len(e); X = O - O.mean(0); g = X.T @ (e - e.mean()) / S; A = X.T @ X / S; d = np.sqrt(np.diag(A)) + 1e-10; A = A / d / d[:, None]; A[np.diag_indices(len(d))] += eps; return -rate * np.linalg.solve(A, g / d) / d
def optimise(c, cls, v, steps, S, rate=.05, eps=1e-3, chains=16, seed=0, log=10, x=None, burn=100, maxt=1e9):
    N = c.N; K = len(v); sg = np.ones(N * N); x = c.start(chains, seed) if x is None else x; hist = []; t0 = time.time(); T = max(1, S // chains); avg = []
    for it in range(steps):
        c.f = np.ascontiguousarray(v[cls]); x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, burn if it == 0 else 3, T, 2, 0); e = o[..., 0].ravel()
        X = xs.reshape(-1, N); O = np.empty((len(X), K)); pair._l.derivs(N, c.f, K, np.ascontiguousarray(cls.ravel()), sg, len(X), np.ascontiguousarray(X), O); ok = np.abs(e - np.median(e)) < 20 * np.median(np.abs(e - np.median(e))) + 1e-9
        dv = sr(O[ok], e[ok], rate, eps); v = v + dv; v = v / np.abs(v).max(); hist.append(pair.mean_se(o[..., 0])[0] / N)
        if it >= steps * .75: avg.append(v)
        if log and it % log == log - 1: print(f"  step {it+1}: E/N {np.mean(hist[-log:]):.5f}  var/N {e[ok].var()/N:.4f}  acc {a.mean():.3f}  {time.time()-t0:.0f} s", flush=True)
        if time.time() - t0 > maxt: break
    return (np.mean(avg, 0) if avg else v), x, hist
def start_f(c, cls, seed, noise=.3):
    """nearest-neighbour singlets with random strengths plus noise"""
    r = np.random.default_rng(seed); K = cls.max() + 1; v = noise * r.standard_normal(K) * .3; b = np.unique(cls[c.bi, c.bj]); v[b] = r.choice([-1, 1], len(b)) * (1 + noise * r.standard_normal(len(b))); return v
if __name__ == "__main__":
    kind, ext, sup = sys.argv[1], tuple(map(int, sys.argv[2].split("x"))), tuple(map(int, sys.argv[3].split("x"))); seed, steps, S, out = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    N, b, cells, nb = cluster(kind, ext); cls = classes(cells, ext, nb, sup); c = pair.Cell(N, b, 1., np.zeros((N, N))); K = cls.max() + 1; v = start_f(c, cls, seed); x = None
    if len(sys.argv) > 8: z = np.load(sys.argv[8]); w = z["f"]; v = np.array([w.ravel()[cls.ravel() == k].mean() for k in range(K)]); x = z["x"]
    print(f"{kind} {ext}: {N} sites, {len(b)} bonds, {K} parameters", flush=True); v, x, h = optimise(c, cls, v, steps, S, seed=seed, x=x, maxt=float(__import__("os").environ.get("MAXT", 1e9))); np.savez(out, f=v[cls], x=x, hist=h, kind=kind, ext=ext, sup=sup)
