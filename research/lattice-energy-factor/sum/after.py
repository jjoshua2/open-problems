"""python after.py states/<name>.npz numbers.json samples     the same table as images.py for one image times the second-order factor: psi' = psi F.  How far does the factor shrink the difference between the images?"""
import json, sys, numpy as np, images, sum2, pair
def corrected(c, G, x, tw, n, every=4):
    one = np.arange(c.N, dtype=np.int32)[None]; x = np.concatenate([x] * (32 // len(x) + 1))[:32].astype(np.int32); sum2.setup(c, one, (0, 0, 1, 0, 0, 1)); x, *_ = sum2.sample(c, x, 7, 200, 1, 1, 0, mode=0); sum2.setup(c, one, tw); x, *_ = sum2.sample(c, x, 9, 40, 1, 1, 0)
    _, o, _, X, _ = sum2.sample(c, x, 10, 0, n, every, 0); X = np.array(X).reshape(-1, c.N); d = c.J / 4; L, E = [], []; f = c.f
    for g in G:
        turn = g[0] < 0; Y = np.ascontiguousarray(X[:, -1 - g if turn else g]); c.f = np.ascontiguousarray(f.T) if turn else f; sum2.setup(c, one, tw); T = sum2.table(c, Y); p = np.empty((len(Y), 1, 3)); sum2.parts(Y, p); F = sum2.factor(T[..., 0], T[..., 1], T[..., 2], *tw); same = Y[:, c.bi] == Y[:, c.bj]
        E.append((np.where(same, d, T[:, :-1, 3] * F[:, :-1] / F[:, -1:] - d)).sum(1)); L.append((p[:, 0, 0] + np.log(np.abs(F[:, -1])), p[:, 0, 1] * np.sign(F[:, -1])))
    c.f = f; R = np.array([s * L[0][1] * np.exp(l - L[0][0]) for l, s in L]); return R.reshape(len(G), 32, -1), np.array(E).reshape(len(G), 32, -1)
if __name__ == "__main__":
    c, V, x = sum2.load(sys.argv[1]); r = json.load(open(sys.argv[2])); n = int(sys.argv[3]); tw = [r[k] for k in ("t", "m", "q", "s", "w", "k")]
    size, exact, G, R0, E0 = images.images(c, x, 4 * n, .05, V); a, ea = images.summary(R0, E0, c.N); R, E = corrected(c, G, x, tw, n); b, eb = images.summary(R, E, c.N); K = len(G); print(sys.argv[1], "t %.3f, one image %.6f, with the factor %.6f" % (tw[0], E0[0].mean() / c.N, E[0].mean() / c.N))
    for k in range(1, K): print("  overlap %.3f -> %.4f(%.4f), log shrinks to %.3f | N(E_g - E)/ln(overlap) %.2f -> %.2f(%.2f)" % (a[k], b[k], eb[k], np.log(b[k]) / np.log(a[k]), c.N * a[K + k] / np.log(a[k]), c.N * b[K + k] / np.log(b[k]), abs(c.N * eb[K + k] / np.log(b[k]))))
    print("  gain of the sum %.6f(%.6f) without the factor, %.6f(%.6f) with it (images corrected first, then added)" % (a[-1], ea[-1], b[-1], eb[-1]))
