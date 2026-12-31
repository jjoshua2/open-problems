"""Shared analysis of order.py files: symmetrised profiles, moment by a rank-one fit to distant pairs, string correlators. Errors from the blocks."""
import numpy as np
def fold(p, lam):
    """charge profile averaged over the stripe period and its reflection y -> -1 - y; last axis = y"""
    q = p.reshape(*p.shape[:-1], -1, lam).mean(-2); return (q + q[..., ::-1]) / 2
def load(f): d = dict(np.load(f)); d["lx"], d["ly"], d["lam"] = map(int, d["geo"]); d["del"] = 1 - int(d["N"]) / d["lx"] / d["ly"]; return d
def jack(f, *a):
    """delete-one-block mean and error of f over arrays whose first axis is the block"""
    k = len(a[0]); T = [x.sum(0) for x in a]; v = np.array([f(*[(t - x[i]) / (k - 1) for t, x in zip(T, a)]) for i in range(k)]); return f(*[t / k for t in T]), np.sqrt((k - 1) * v.var(0))
def cprof(d): lam, lx, ly = d["lam"], d["lx"], d["ly"]; return jack(lambda n: 1 - fold(n.reshape(lx, ly).mean(0), lam), d["n"])
def stag(C, lx, ly, lam):
    """C(dx; y, y') with the antiferromagnetic sign (-1)^(dx + y - y') removed"""
    C = C.reshape(lx, ly, lx, ly); X = np.arange(lx); s = (-1.0) ** (np.arange(ly)[:, None] + np.arange(ly)[None]); return np.stack([(-1.0) ** dx * s * np.mean([C[x, :, (x + dx) % lx] for x in X], 0) for dx in range(lx)])
def moment(G, lx, ly, lam, rmin=5, it=200):
    """M(y), y = 0..lam/2-1 (0 = next to the wall between y = -1 and 0), from G = M M' over pairs with |dx| + |dy| >= rmin; odd about y = -1/2 and odd under y -> y + lam"""
    y = np.arange(ly); dx = np.minimum(np.arange(lx), lx - np.arange(lx)); dy = np.abs(y[:, None] - y[None]); dy = np.minimum(dy, ly - dy); w = (dx[:, None, None] + dy[None] >= rmin) * 1.; z = y % (2 * lam); s = np.where(z < lam, 1., -1.); r = z % lam; r = np.minimum(r, lam - 1 - r); h = lam // 2
    A = np.zeros((h, h)); B = np.zeros((h, h)); np.add.at(A, (np.broadcast_to(r[:, None], (ly, ly)), np.broadcast_to(r[None], (ly, ly))), (w * G * (s[:, None] * s[None])).sum(0)); np.add.at(B, (np.broadcast_to(r[:, None], (ly, ly)), np.broadcast_to(r[None], (ly, ly))), w.sum(0)); m = np.ones(h) * .3
    for _ in range(it): m = .5 * m + .5 * (A @ m) / (B @ (m * m) + 1e-30)
    return m
def mprof(d, rmin=5): return jack(lambda C: moment(stag(C, d["lx"], d["ly"], d["lam"]), d["lx"], d["ly"], d["lam"], rmin), d["C"])
if __name__ == "__main__":
    import sys; np.set_printoptions(precision=4, suppress=True, linewidth=170)
    for f in sys.argv[1:]:
        d = load(f); print("\n" + f, "E", d["eO"].mean().round(5), "doping", d["del"]); lam = d["lam"]; c, ce = cprof(d); print("holes per site (1-n) from the wall:", c[: lam // 2], "+-", ce[: lam // 2]); D, De = jack(lambda n: fold(n.reshape(d["lx"], d["ly"]).mean(0), lam), d["D"]); print("doublons", D[: lam // 2], "+-", De[: lam // 2])
        for r in (3, 5, 7): m, me = mprof(d, r); print("moment", r, m, "+-", me)
        G, Ge = jack(lambda C: stag(C, d["lx"], d["ly"], lam), d["C"]); Z, _ = jack(lambda C: stag(C, d["lx"], d["ly"], lam), d["Z"])
        print("same column x, staggered C from y0=3 (domain centre) along y", G[0][3]); print("same, Sz Sz", Z[0][3]); print("along x at y=0 (wall) ", G[:, 0, 0]); print("along x at y=3", G[:, 3, 3]); print("err", Ge[0][3][:8])
        S, Se = jack(lambda s: s.reshape(-1, lam, d["ly"]).mean(0), d["S"]); st = -1.0; print("string, from y0=3:", -S[3]); print("string, from y0=0:", -S[0]); print("plain (-1)^(d) C from y0=3 ordered by d", np.array([G[0][3][(3 + k) % d['ly']] for k in range(d['ly'])])); print('mean parity string alone from y0=3', jack(lambda s: s.reshape(-1, lam, d["ly"]).mean(0), d["W"])[0][3])
