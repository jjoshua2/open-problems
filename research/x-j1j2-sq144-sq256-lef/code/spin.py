"""Two steps with K = H + c sum_pairs S_i.S_j in place of H, for hosts with broken spin symmetry: the total-spin term removes the high-spin part of the host.  One sample of the plain two-step state, reweighted for each c.
python spin.py cell host.npz samples_per_chain chains t s c [c ...] [save=out.npz: the best c]"""
import sys, time, numpy as np, scipy.linalg as sl, pair, cells, second
def spin2(c, X):
    """<S^2> of the host on each configuration"""
    second.dense(c, K=1 - np.eye(c.N)); z = pair.Cell(c.N, [(0, 1)], 0., c.f); T = second.table2(z, second.near(z, -1), X); second.dense(c, None); return 2 * T[:, -1, 0] + .75 * c.N
def table(c, X, lam): second.dense(c, lam or None); T = second.table2(c, second.near(c, -1), X); second.dense(c, None); bad = (T[..., 1] > 1e14) | ~np.isfinite(T).all(-1); T[bad] = T[:, -1:].repeat(T.shape[1], 1)[bad]; T[..., 3][bad] = 0; return T
def solve(d, T, X, F0, C):
    """3 x 3 eigenvalue problem -> energy per site, error, held-out, one step, t, s, m, w"""
    N = d.N; n = len(X) // C; m, w = np.median(T[:, -1, 0]), np.median(T[:, -1, 2]); u, v = T[..., 0] - m, T[..., 2] - w; e0 = (np.where(X[:, d.bi] == X[:, d.bj], 1, -1) * d.J / 4).sum(1); B = [np.ones_like(u), u, v + u * u]
    Y = np.stack([g[:, -1] / F0 for g in B], 1); H = np.stack([(e0 * g[:, -1] + (T[:, :-1, 3] * g[:, :-1]).sum(1)) / F0 for g in B], 1); Y, H = Y.reshape(C, n, 3), H.reshape(C, n, 3); S = np.einsum("cni,cnj->cij", Y, Y); h = np.einsum("cni,cnj->cij", Y, H); al = np.ones(C, bool); ev = np.arange(C) % 2 == 0
    def eig(k, K=3): a, b = S[k].sum(0)[:K, :K], h[k].sum(0)[:K, :K]; b = (b + b.T) / 2; D = 1 / np.sqrt(np.diag(a)); e, U = sl.eigh(b * D * D[:, None], a * D * D[:, None]); return e[0] / N, U[:, 0] * D
    val = lambda p, k: p @ h[k].sum(0) @ p / (p @ S[k].sum(0) @ p) / N
    e, p = eig(al); jk = np.array([val(p, np.arange(C) != k) for k in range(C)]); return e, np.sqrt((C - 1) / C * ((jk - jk.mean())**2).sum()), (val(eig(ev)[1], ~ev) + val(eig(~ev)[1], ev)) / 2, eig(al, 2)[0], -p[1] / p[0], p[2] / p[0], m, w
if __name__ == "__main__":
    a = [q for q in sys.argv[1:] if "=" not in q]; o = dict(q.split("=") for q in sys.argv[1:] if "=" in q); name, host = a[:2]; n, C = int(a[2]), int(a[3]); t, s = float(a[4]), float(a[5]); t0 = time.time(); L, M, b, J = cells.cell(name); N = L * M; z = np.load(host); c = pair.Cell(N, b, J, z["f"]); x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]; nr = second.near(c, -1)
    x, q, _, xs = c.run(x, pair.HOST, 1, 80, 120, 2, 0, mode=0); m = q[..., 0].mean(); w = float(np.median(second.table2(c, nr, xs[:, -1])[:, -1, 2])); print("host %.6f  S^2 %.2f(%.2f)" % (m / N, *pair.mean_se(spin2(c, np.ascontiguousarray(xs[:, ::10].reshape(-1, N))).reshape(C, -1))), f"{time.time()-t0:.0f} s", flush=True)
    tw = [t, m, 1e3, s, w, .2, .3, 1e-9]; x, q, _, xs = second.run2(c, nr, x, tw, 2, 40, n, 3, 0); X = np.ascontiguousarray(xs.reshape(-1, N)); F0 = np.sqrt(q[..., 3].ravel()**2) ; print("samples", len(X), f"{time.time()-t0:.0f} s", flush=True); best = None
    for l in map(float, a[6:]):
        T = table(c, X, l); r = solve(c, T, X, F0, C); print("c %.3f: two steps %.6f(%.6f)  held-out %.6f  one step %.6f  t %.4f s %.4f" % (l, *r[:6]), f"{time.time()-t0:.0f} s", flush=True)
        if best is None or r[2] < best[1][2]: best = (l, r)
    if "save" in o: l, r = best; np.savez_compressed(o["save"], name=name, f=z["f"], x=x, lam=l, tw=[r[4], r[6], 1e3, r[5], r[7], .2, 0., 1e-9])
