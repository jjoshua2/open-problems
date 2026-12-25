"""Paired energy difference of two dressed states that share the factor: python compare.py A.npz B.npz T seed chains draws.  Samples come from A' (A = reference)."""
import sys, time, numpy as np, fn, dress, smooth, jstate as js
def st(z, p=""): return smooth.engine({k: z[p + k] for k in js.init()}, 30)
if __name__ == "__main__":
    a, b = np.load(sys.argv[1]), np.load(sys.argv[2]); T = float(sys.argv[3]) * 1e-3; seed, ch, dr = map(int, sys.argv[4:7]); A, Bs = st(a), st(b); ref = st(b, "ref_") if "ref_u" in b.files else A; D = b["D"]; tw = [2, T / 2, D[1], D[2], D[3], 0., T]; t = time.time()
    x = a["x"][np.random.default_rng(seed).choice(len(a["x"]), ch)]; out = []
    for S, O in ((A, Bs), (Bs, A)):
        xs, _ = fn.dvmc(S, tw, x, seed, 500, dr, 20, .13 if fn.N == 26 else .1, ref); o = fn.denergy(S, tw, xs, 1e-3, 8, ref); g = o[..., 2] - o[..., 0]; p = O.ev(xs)[0].reshape(*o.shape[:2], 6); q = S.ev(xs)[0].reshape(*o.shape[:2], 6); w = p[..., 1] * q[..., 1] * np.exp(p[..., 0] - q[..., 0] - (p[..., 0] - q[..., 0]).mean()); w = w * w
        d = dress.jack(lambda i: (w[i] * (p[i][..., 4] + g[i])).sum() / w[i].sum() - o[i][..., 2].mean(), ch); out.append(d); print("sampled from", "A" if S is A else "B", "E %.1f +- %.1f" % fn.mean_se(o[..., 2]), "other minus this %.2f +- %.2f" % d, "ESS %.2f" % (w.sum()**2 / (w * w).sum() / w.size), "%.0fs" % (time.time() - t), flush=True)
    print("B - A: %.2f +- %.2f" % ((out[0][0] - out[1][0]) / 2, .5 * np.hypot(out[0][1], out[1][1])))
