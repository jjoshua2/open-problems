"""Sample a guess of the second-order state, then choose its numbers.  python scan.py cell host.npz samples_per_chain t s out.json [chains] [burn]"""
import sys, time, json, numpy as np, pair, cells, second
if __name__ == "__main__":
    name, start, n, t, s, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]; C = int(sys.argv[7]) if len(sys.argv) > 7 else 32; B = int(sys.argv[8]) if len(sys.argv) > 8 else 20; t0 = time.time()
    L, M, b, J = cells.cell(name); z = np.load(start); c = pair.Cell(L * M, b, J, z["f"]); x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]; nr = second.near(c, -1)
    x, o, a, xs = c.run(x, pair.HOST, 1, 80, 200, 2, 0, mode=0); m, se = pair.mean_se(o[..., 0]); q = 1.5 * float(np.median(o[..., 1])); T = second.table2(c, nr, xs[:, -1])[:, -1]; w = float(np.median(T[:, 2])); k = 4 * float(np.median(np.abs(T[:, 2] - w))); print(name, f"host {m/c.N:.6f}({se/c.N:.6f}) var/N {o[..., 0].var()/c.N:.4f} q/N {q/c.N:.3f} w/N {w/c.N:.4f} k/N {k/c.N:.3f} {time.time()-t0:.0f} s", flush=True)
    tw = [t, m, q, s, w, .25, .5, k]; x, o, a, xs = second.run2(c, nr, x, tw, 2, B, n, 2, 0); X = xs.reshape(-1, c.N); print(f"sampled {len(X)} acc {a.mean():.3f} {time.time()-t0:.0f} s", flush=True); T = second.table2(c, nr, X); np.savez(out.replace('.json', '_T.npz'), T=T, X=X, tw=tw); print(f"table {time.time()-t0:.0f} s"); r = second.tune(c, T, X, tw, C, it=0); print("as sampled %.6f(%.6f)" % r[1:3])
    one = [.25, m, np.log(q), 0., np.log(k)]; print("first order", *second.tune(c, T, X, tw, C, start=one, free=(0,)))
    for fr in ((0, 3), (0, 1, 2, 3, 4)): r = second.tune(c, T, X, tw, C, free=fr); print("second order, free", fr, np.round(r[0], 4), "%.6f(%.6f) eff %.3f" % r[1:], flush=True)
    json.dump(dict(cell=name, host=m / c.N, tw=[float(v) for v in r[0]], energy=float(r[1]), se=float(r[2])), open(out, "w"), indent=1); np.savez(out.replace(".json", "_x.npz"), x=x)
