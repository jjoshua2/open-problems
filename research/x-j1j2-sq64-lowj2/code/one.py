"""python one.py two_state.npz out.npz : keep the sampled tables? No. Build the one-step state from a host by reusing two.py's samples is not stored.
Instead: python one.py cell host.npz out.npz samples_per_chain [chains]  -- same as two.py but keeps only the one-step coefficient (s = 0)."""
import sys, time, numpy as np, scipy.linalg as sl, pair, cells, second
name, host, out, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); C = int(sys.argv[5]) if len(sys.argv) > 5 else 64; t0 = time.time()
L, M, b, J = cells.cell(name); N = L * M; z = np.load(host); c = pair.Cell(N, b, J, z["f"]); x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]; nr = second.near(c, -1)
x, o, a, xs = c.run(x, pair.HOST, 1, 80, 120, 2, 0, mode=0); m, se = pair.mean_se(o[..., 0]); q = 1.5 * float(np.median(o[..., 1])); w = float(np.median(second.table2(c, nr, xs[:, -1])[:, -1, 2])); print(name, "host %.6f(%.6f)" % (m / N, se / N), f"var/N {o[..., 0].var()/N:.4f} {time.time()-t0:.0f} s", flush=True)
t, s = .35, .025; tw = [t, m, q, s, w, .2, .3, 1e-9]; x, o, a, xs = second.run2(c, nr, x, tw, 2, 40, n, 3, 0); X = np.ascontiguousarray(xs.reshape(-1, N)); T = second.table2(c, nr, X); bad = (T[..., 1] > 1e14) | ~np.isfinite(T).all(-1); T[bad] = T[:, -1:].repeat(T.shape[1], 1)[bad]; T[..., 3][bad] = 0
u, v = T[..., 0] - m, T[..., 2] - w; F0 = np.sqrt((1 - t * u[:, -1] + s * (v + u * u)[:, -1])**2 + .09); d = (np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * J / 4).sum(1); B = [np.ones_like(u), u, v + u * u]; loc = lambda g: (d * g[:, -1] + (T[:, :-1, 3] * g[:, :-1]).sum(1)) / F0
Y = np.stack([g[:, -1] / F0 for g in B], 1); H = np.stack([loc(g) for g in B], 1); ch = np.repeat(np.arange(C), n); Ss = np.stack([Y[ch == k].T @ Y[ch == k] for k in range(C)]); Hs = np.stack([Y[ch == k].T @ H[ch == k] for k in range(C)])
def solve(keep, K=3): S, h = Ss[keep].sum(0)[:K, :K], Hs[keep].sum(0)[:K, :K]; h = (h + h.T) / 2; D = 1 / np.sqrt(np.diag(S)); e, U = sl.eigh(h * D * D[:, None], S * D * D[:, None]); return e[0] / N, U[:, 0] * D
def value(p, keep): return p @ Hs[keep].sum(0)[:len(p), :len(p)] @ p / (p @ Ss[keep].sum(0)[:len(p), :len(p)] @ p) / N
ev = np.arange(C) % 2 == 0; al = np.ones(C, bool); p1 = solve(al, 2)[1]; held = (value(solve(ev, 2)[1], ~ev) + value(solve(~ev, 2)[1], ev)) / 2; jk = np.array([value(p1, np.arange(C) != k) for k in range(C)])
print("none %.6f  one step %.6f(%.6f)  held-out %.6f" % (solve(al, 1)[0], solve(al, 2)[0], np.sqrt((C - 1) / C * ((jk - jk.mean())**2).sum()), held), end="  ")
tw = [-p1[1] / p1[0], m, q, 0.0, w, .2, 0., 1e-9]; print("t %.4f s 0" % tw[0], f"{time.time()-t0:.0f} s", flush=True); np.savez_compressed(out, name=name, f=z["f"], x=x, tw=tw)
