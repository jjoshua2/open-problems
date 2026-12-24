"""Refine a pair state by changing only the amplitudes between sites closer than R; the others stay as they are.
python3 nearfit.py start.npz R rate steps samples seconds seed out.npz"""
import sys, time, numpy as np, wide, pair, opt, signsearch, compact
start, R, rate, steps, S, maxt, seed, out = sys.argv[1], *map(float, sys.argv[2:4]), *map(int, sys.argv[4:6]), float(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
z = np.load(start); B = wide.Box(str(z["box"])); N = B.N; f = z["f"].astype(float); f /= np.abs(f).max(); full = signsearch.cubic(B); d = compact.dist(B); near = (d < R) & (d > .1); u, k = np.unique(full[near], return_inverse=True); cls = np.full((N, N), len(u), np.int32); cls[near] = k; K = len(u) + 1
c = pair.Cell(N, B.b, 1., f); x = z["x"]; one = np.ones(N * N); hist = []; avg = []; t0 = time.time(); print(K - 1, "numbers", flush=True); add = np.zeros(K)
for it in range(steps):
    c.f = np.ascontiguousarray(f + add[cls]); x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, 30 if it == 0 else 3, S // len(x), 2, 0); e = o[..., 0].ravel(); X = np.ascontiguousarray(xs.reshape(-1, N)); O = np.empty((len(X), K)); pair._l.derivs(N, c.f, K, np.ascontiguousarray(cls.ravel()), one, len(X), X, O)
    hist.append(e.mean() / N); add[:-1] += opt.sr(O[:, :-1], e, rate, 1e-3); avg.append(add.copy())
    if time.time() - t0 > maxt: break
f = f + np.mean(avg[-max(1, len(avg) // 4):], 0)[cls]; y = dict(z); y.update(f=(f / np.abs(f).max()).astype(np.float32), x=x, hist=hist); np.savez_compressed(out, **y); print(B.N, "sites, near pairs up to", R, "energies", np.round(hist, 5).tolist(), f"{time.time() - t0:.0f} s", flush=True)
