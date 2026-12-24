"""Fit a pair state for the energy of its symmetric mixture Psi = sum_g psi(gx), g over the 8 operations that keep the hexagon pattern and are not translations of the cubic cell.
Samples come from one version |psi|^2 and are reweighted by |Psi/psi|^2.
python3 mixfit.py start.npz rate steps samples seconds seed out.npz      steps 0: only the energy
Build: g++ -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -DPAIR_CPP='"/path/to/lattice-energy-factor/pair.cpp"' -o libmixed.so mixed.cpp"""
import os, sys, time, ctypes, numpy as np, wide, pair, opt, signsearch, pattern_symmetry as ps
from numpy.ctypeslib import ndpointer as nd
_m = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libmixed.so")); I = ctypes.c_int; ip = nd(np.int32, flags="C"); dp = nd(float, flags="C"); _m.versions.argtypes = [I, I, ip, ip, dp, dp, I, ip, I, ip, dp]
def versions(c, G, X): o = np.empty((len(X), len(G), 3)); _m.versions(c.N, len(c.bi), c.bi, c.bj, c.J, c.f, len(G), G, len(X), X, o); return o
def group(B, c, x):
    """the 8 operations: maps that keep the state's own strong bonds (sampled 4 Sz Sz below -0.45), one per class modulo cubic translations"""
    xs = c.run(x, pair.HOST, 5, 60, 200, 4, 0, mode=0)[3].reshape(-1, B.N); S = {frozenset(map(int, b)) for b in B.b if (xs[:, b[0]] * xs[:, b[1]]).mean() < -.45}; assert len(S) == B.N // 2 and len({i for b in S for i in b}) == B.N, len(S)
    G = np.array(ps.maps(B, S), np.int32); T = {tuple(B.shift(np.array(v))) for v in np.ndindex(6, 6, 6)}; seen = set(); out = []
    for g in sorted(G.tolist(), key=lambda g: g != list(range(B.N))):
        if tuple(g) in seen: continue
        out.append(g); seen |= {tuple(np.array(g)[list(t)]) for t in T}
    return np.array(out, np.int32)
def mixture(o):
    """from versions(): amplitude ratio Psi/psi, share of each version in Psi, local energy of Psi.  Version 0 is the identity"""
    r = o[:, :, 1] * o[:, :1, 1] * np.exp(o[:, :, 0] - o[:, :1, 0]); R = r.sum(1); p = r / R[:, None]; return R, p, (p * o[:, :, 2]).sum(1)
def energy(w, e, C):
    al = np.arange(C); w, e = w.reshape(C, -1), e.reshape(C, -1); return pair.jack(lambda k: (w[k] * e[k]).sum() / w[k].sum(), C)
if __name__ == "__main__":
    z = np.load(sys.argv[1]); rate, steps, Sn, maxt, seed, out = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]; B = wide.Box(str(z["box"])); N = B.N; f = z["f"].astype(float); cls = signsearch.cubic(B); K = cls.max() + 1; v = wide.bin_(cls, f, K); C = 16; x = z["x"][:16]; c = pair.Cell(N, B.b, 1., np.ascontiguousarray(v[cls])); G = group(B, c, x); one = np.ones(N * N); t0 = time.time(); hist = []; avg = []; flat = np.ascontiguousarray(cls.ravel())
    def sample(it, first): global x; x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, 60 if first else 3, Sn // C, 2, 0); X = np.ascontiguousarray(xs.reshape(-1, N)); return X, o[..., 0].ravel(), versions(c, G, X)
    X, e1, o = sample(0, True); R, p, e = mixture(o); E, se = energy(R**2, e, C); print(len(G), "versions; identity check %.1e" % np.abs(o[:, 0, 2] - e1).max(), "overlaps", np.round((R[:, None] * p).mean(0), 3).tolist(), "one %.5f mixture %.5f(%.5f) effective %.2f" % (e1.mean() / N, E / N, se / N, (R**2).sum()**2 / (R**4).sum() / len(R)), flush=True)
    for it in range(1, steps + 1):
        w = R**2 / (R**2).mean(); O = np.zeros((len(X), K)); buf = np.empty((len(X), K))
        for k in range(len(G)): Y = np.ascontiguousarray(X[:, G[k]]); pair._l.derivs(N, c.f, K, flat, one, len(X), Y, buf); O += p[:, k, None] * buf
        ok = (np.abs(e - np.median(e)) < 20 * np.median(np.abs(e - np.median(e)))) & (w < 50); W = w[ok] / w[ok].sum(); Y = O[ok] - W @ O[ok]; d = e[ok] - W @ e[ok]; hist.append((W @ e[ok] / N, e1.mean() / N)); g = Y.T @ (W * d); A = (Y * W[:, None]).T @ Y; s = np.sqrt(np.diag(A)) + 1e-10; A = A / s / s[:, None]; A[np.diag_indices(K)] += 3e-3; v = v - rate * np.linalg.solve(A, g / s) / s; v /= np.abs(v).max(); avg.append(v)
        if time.time() - t0 > maxt or it == steps: break
        c.f = np.ascontiguousarray(v[cls]); X, e1, o = sample(it, False); R, p, e = mixture(o)
    if steps:
        v = np.mean(avg[-max(1, len(avg) // 4):], 0); c.f = np.ascontiguousarray(v[cls]); Sn = max(Sn, 8000); X, e1, o = sample(9999, True); R, p, e = mixture(o); E, se = energy(R**2, e, C); y = dict(z); y.update(f=v[cls].astype(np.float32), x=x, hist=np.array(hist)[:, 0], versions=G); np.savez_compressed(out, **y); h = np.array(hist)
        print(len(hist), "steps, mixture by quarters", [round(float(q[:, 0].mean()), 5) for q in np.array_split(h, 4)], "one version", [round(float(q[:, 1].mean()), 5) for q in np.array_split(h, 4)], "| final mixture %.5f(%.5f), one %.5f" % (E / N, se / N, e1.mean() / N), "overlaps", np.round((R[:, None] * p).mean(0), 2).tolist(), f"{time.time() - t0:.0f} s")
