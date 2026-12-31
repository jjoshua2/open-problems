"""python images.py states/<name>.npz samples [least overlap]     (without the limit: the images stored in the file)     what each image g of a pair state brings to the sum of images, from samples of the state alone:
overlap o_g = <psi|g psi>/<psi|psi> = <r>, r = psi(x g)/psi(x), and energy E_g = <psi|H g|psi>/<psi|g psi> = <r E_L(x g)>/<r>.  Then the sum has the energy  sum_g o_g E_g / sum_g o_g."""
import os, sys, numpy as np; h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [h, h + "/sum2", h + "/..", h + "/../second"]
import copies, pair, sum2
def images(c, x, n, least=.05, G=None):
    """samples, one g per distinct image with acceptance above `least` (or the given ones), and the tables r, E of shape (images, chains, samples)"""
    known = G is not None and len(G) > 1; G = G if known else copies.automorphisms(c.N, c.bi, c.bj, c.J); G = G if known or np.allclose(c.f, c.f.T) else np.concatenate([G, -1 - G]); x = np.concatenate([x] * (32 // len(x) + 1))[:32].astype(np.int32)
    sum2.setup(c, np.arange(c.N, dtype=np.int32)[None], (0, 0, 1, 0, 0, 1)); x, *_ = sum2.sample(c, x, 7, 200, 1, 1, 0, mode=0); _, o, _, X, _ = sum2.sample(c, x, 8, 0, n, max(2, 320 // n), 0, mode=0); X = np.array(X).reshape(-1, c.N); Q = X[::max(1, len(X) // 48)][:48]
    turned = lambda Y, g: Y[:, -1 - g if g[0] < 0 else g]; l0, s0 = copies.dets(c, Q); r = np.array([s0 * s * np.exp(np.clip(l - l0, -50, 50)) for l, s in (copies.dets(c, turned(Q, g), g[0] < 0) for g in G)]); a = np.minimum(1, r**2).mean(1); keep = [int(np.nonzero((G == np.arange(c.N)).all(1))[0][0])]
    for k in np.argsort(-a):
        if a[k] < least and not known: break
        if all(np.abs(r[k] - r[j]).max() > 1e-5 for j in keep): keep.append(int(k))
    sum2.setup(c, G[keep], (0, 0, 1, 0, 0, 1)); o = np.empty((len(X), len(keep), 3)); sum2.parts(X, o); L, S, E = o.transpose(2, 1, 0); R = S * S[0] * np.exp(L - L[0])
    return len(G), int((np.abs(np.abs(r) - 1).max(1) < 1e-5).sum()), G[keep], R.reshape(len(keep), 32, -1), E.reshape(len(keep), 32, -1)
def summary(R, E, N):
    """per image: overlap, error, (E_g - E_1) per site and error; and the plain sum's energy minus one image's"""
    f = lambda al: np.concatenate([R[:, al].mean((1, 2)), ((R * E)[:, al].mean((1, 2)) / R[:, al].mean((1, 2)) - E[0, al].mean()) / N, [((R * E)[:, al].mean((1, 2)).sum() / R[:, al].mean((1, 2)).sum() - E[0, al].mean()) / N]]); al = np.arange(R.shape[1]); j = np.array([f(np.delete(al, i)) for i in al]); return f(al), np.sqrt((len(al) - 1) * j.var(0))
if __name__ == "__main__":
    c, V, x = sum2.load(sys.argv[1]); V = None if len(sys.argv) > 3 else V; n = int(sys.argv[2]); size, exact, G, R, E = images(c, x, n, float(sys.argv[3]) if len(sys.argv) > 3 else .05, V); v, e = summary(R, E, c.N); K = len(G)
    print(sys.argv[1], f"{size} symmetries, {exact} exact, {K} images above the limit, one image {E[0].mean() / c.N:.6f}")
    for k in range(K): print("  overlap %.3f(%.3f)  E_g - E %.6f(%.6f) per site, times N %.3f, over -ln(overlap) %.3f%s" % (v[k], e[k], v[K + k], e[K + k], c.N * v[K + k], c.N * v[K + k] / max(1e-9, -np.log(abs(v[k]))), "  turned" if G[k][0] < 0 else ""))
    print("  plain sum minus one image: %.6f(%.6f) per site, %.3f(%.3f) in all" % (v[-1], e[-1], c.N * v[-1], c.N * e[-1]), flush=True)
