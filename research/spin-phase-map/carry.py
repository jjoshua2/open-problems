"""Carry a pair state that repeats every cubic cell (16 sites) to another box and refine it there.
python3 carry.py small.npz box R rate steps samples seconds seed out [start.npz]     start.npz: continue a state of that box instead of copying
Copied: f between sites closer than R, by position in the cell and displacement.  Walkers start with one up and one down spin on each strong bond."""
import os, sys, time, numpy as np, wide, pair, opt, signsearch, pattern_symmetry as ps
def home(small, p):
    """site of the small box at the same place in the cubic cell"""
    return small.ix[small.key(p - np.floor(p + 1e-7))]
def images(B): g = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]); return g @ B.L
def carry(A, f, B, R):
    v = images(B); F = np.zeros((B.N, B.N))
    for i in range(B.N):
        d = B.pos - B.pos[i]; D = d[None] + v[:, None]; r = np.linalg.norm(D, axis=2); k = r.argmin(0); a = home(A, B.pos[i]); ties = (np.abs(r - r.min(0)) < 1e-6)
        for j in range(B.N):
            if 1e-6 < r[k[j], j] < R: F[i, j] = np.mean([f[a, A.ix[A.key(A.pos[a] + D[q, j])]] for q in np.nonzero(ties[:, j])[0]])
    return F
def start(A, B, r, C=16):
    S = ps.strong(A, A.pattern()); mate = {}
    for s in S: i, j = s; mate[i], mate[j] = j, i
    x = np.zeros((C, B.N), np.int32); v = images(A)
    for i in range(B.N):
        a = home(A, B.pos[i]); d = A.pos[mate[a]] - A.pos[a] + v; d = d[np.linalg.norm(d, axis=1).argmin()]; j = B.ix[B.key(B.pos[i] + d)]
        if x[0, i] == 0: u = r.choice([-1, 1], C); x[:, i] = u; x[:, j] = -u
    return x
if __name__ == "__main__":
    small, box, R, rate, steps, S, maxt, seed, out = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:5]), *map(int, sys.argv[5:7]), float(sys.argv[7]), int(sys.argv[8]), sys.argv[9]
    z = np.load(small); A = wide.Box(str(z["box"])); B = wide.Box(box); r = np.random.default_rng(seed); cls, K = wide.cut(B, signsearch.cubic(B), R)
    if len(sys.argv) > 10: y = np.load(sys.argv[10]); F, x = y["f"].astype(float), y["x"]
    else: F = carry(A, z["f"].astype(float), B, R); x = start(A, B, r); assert (x.sum(1) == 0).all() and np.allclose(F, F.T)
    v = wide.bin_(cls, F, K); print("spread within classes", np.abs(v[cls] - F).max().round(6), "| kept", K - 1, "numbers", flush=True); c = pair.Cell(B.N, B.b, 1., v[cls]); t0 = time.time()
    if steps: v, x, h = opt.optimise(c, cls, v, steps, S, rate=rate, seed=seed, log=0, x=x, burn=30, maxt=maxt, eps=float(os.environ.get("EPS", 1e-3)))
    else: x, o, _, _ = c.run(x, pair.HOST, seed, 80, S // 16, 2, 0, mode=0); e = pair.mean_se(o[..., 0]); h = [e[0] / B.N]; print("energy %.5f(%.5f)" % (e[0] / B.N, e[1] / B.N))
    kind = "pyrochlore-cubic" if B.cubic else "pyrochlore"; np.savez_compressed(out, f=v[cls].astype(np.float32), x=x, hist=h, box=box, kind=kind, ext=np.array(B.ext)); print(box, B.N, "sites R", R, "first %.5f" % h[0], "quarters", " ".join("%.5f" % np.mean(q) for q in np.array_split(h, min(4, len(h)))), len(h), "steps", f"{time.time() - t0:.0f} s", flush=True)
