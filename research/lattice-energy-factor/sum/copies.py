"""python copies.py cell [samples]     which lattice symmetries turn a pair state of ../second/cells.json into a nearby copy of itself: overlaps <psi(xg)/psi(x)> over |psi|^2, sign of the spin amplitude included.
Any lattice: the symmetries are all automorphisms of the bond graph."""
import os, sys, numpy as np; h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [h, h + "/..", h + "/../second"]
import hosts, pair, second
def automorphisms(N, bi, bj, most=200000):
    A = np.zeros((N, N), int); np.add.at(A, (bi, bj), 1); A = A + A.T; D = np.full((N, N), 99); np.fill_diagonal(D, 0); R = np.eye(N, dtype=bool); d = 0
    while (D == 99).any(): d += 1; R2 = (R.astype(int) @ (A > 0) > 0); D[R2 & (D == 99)] = d; R = R2
    base = []; key = np.zeros((N, 0), int)
    while len(np.unique(key, axis=0)) < N: c = max(range(N), key=lambda s: len(np.unique(np.c_[key, D[:, s]], axis=0))); base.append(c); key = np.c_[key, D[:, c]]
    look = {tuple(k): i for i, k in enumerate(key)}; out = []; part = [[]]
    for n, b in enumerate(base): part = [p + [y] for p in part for y in range(N) if all(D[y, p[k]] == D[b, base[k]] for k in range(n))]
    for p in part:
        g = [look.get(tuple(D[y, p]), -1) for y in range(N)]                  # g: y -> site with the same distances to the base as y has to the images
        if -1 not in g and len(set(g)) == N and (A[np.ix_(g, g)] == A).all(): out.append(g)
    return np.array(out, np.int32)
def logs(c, X): o = np.empty((len(X), 4)); w = np.empty((len(X), len(c.bi), 3)); e = np.empty(len(X)); pair._l.probe(c.N, len(c.bi), c.bi, c.bj, c.J, c.f, np.array([0., 0., 1., 2.]), len(X), np.ascontiguousarray(X, np.int32), o, w, e); return o[:, 0], o[:, 1] * (-1.)**((X > 0) * np.arange(c.N)).sum(1)
def dets(c, X):
    s, l = np.linalg.slogdet(np.stack([c.f[np.ix_(np.nonzero(x > 0)[0], np.nonzero(x < 0)[0])] for x in X])); return l, s * (-1.)**((X > 0) * np.arange(c.N)).sum(1)
if __name__ == "__main__":
    c, x, tw, _ = hosts.cell(sys.argv[1]); n = int(sys.argv[2]) if len(sys.argv) > 2 else 64; G = automorphisms(c.N, c.bi, c.bj); print(sys.argv[1], len(G), "symmetries", flush=True)
    X = c.run(np.concatenate([x] * (64 // len(x) + 1))[:64], pair.HOST, 3, 60, max(1, n // 64), 8, 0, mode=0)[3].reshape(-1, c.N)[:n]; l0, s0 = dets(c, X); r = np.array([s0 * s * np.exp(np.clip(l - l0, -50, 50)) for l, s in (dets(c, X[:, g]) for g in G)]); m = np.median(r, 1); a = np.minimum(1, r**2).mean(1); o = np.argsort(-a)      # a: Metropolis acceptance of g, 1 for an exact symmetry
    exact = np.abs(np.abs(r) - 1).max(1) < 1e-6; print("exact symmetries", exact.sum(), "| largest acceptances of the others", [(round(float(a[k]), 3), round(float(r[k].mean()), 2)) for k in o if not exact[k]][:24], "| above 0.2:", int((a[~exact] > .2).sum()), "above 0.05:", int((a[~exact] > .05).sum()), flush=True); 
    keep = [int(np.nonzero((G == np.arange(c.N)).all(1))[0][0])]      # one operation per copy: copies that differ by an exact symmetry have the same amplitudes
    for k in o:
        if a[k] > .1 and r[k].mean() > .1 and all(np.abs(r[k] - r[j]).max() > 1e-6 for j in keep): keep.append(int(k))
    R = r[keep].sum(0); print("versions", len(keep), "mean ratios", np.round(r[keep].mean(1), 2), flush=True)
    if len(sys.argv) > 3: np.savez_compressed(sys.argv[3], f=c.f, bi=c.bi, bj=c.bj, J=c.J, x=x.astype(np.int8), versions=G[keep])
