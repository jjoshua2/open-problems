"""python long.py cell seed out.npz stop [chains] [chunk]     long direct sampling in chunks, saved after each chunk and resumed from the file.
Half of the chains start from stored configurations, half from random ones. stop: time in UTC, such as 2026-12-31T02:00. The rows keep every sample."""
import datetime as D, os, sys, time, numpy as np, hosts, pair, second
name, s, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; stop = D.datetime.fromisoformat(sys.argv[4] + "+00:00").timestamp(); C = int(sys.argv[5]) if len(sys.argv) > 5 else 32; n = int(sys.argv[6]) if len(sys.argv) > 6 else 40
c, x, tw, r = hosts.cell(name); h = C // 2; tw[6] = 0; nr = second.near(c, -1); took = 0
if os.path.exists(out): z = np.load(out); x, o, k = z["x"], z["o"], int(z["k"])
else:
    x = np.concatenate([np.concatenate([x] * (h // len(x) + 1))[:h], c.start(C - h, s)]); x, *_ = c.run(x, pair.factor(.2, tw[1], tw[2]), 700 + s, 300, 1, 1, 0); x, *_ = second.run2(c, nr, x, tw, 10**6 * s, 60, 1, 2, 1); o, k = np.empty((C, 0, 5)), 0
f = lambda y: "%.6f(%.6f)" % pair.mean_se(y)
while time.time() + 1.2 * took < stop:
    t0 = time.time(); k += 1; x, p, *_ = second.run2(c, nr, x, tw, 10**6 * s + k, 0, n, 2, 1); o = np.concatenate([o, p], 1); np.savez(out + ".tmp.npz", x=x, o=o, k=k); os.replace(out + ".tmp.npz", out); took = time.time() - t0; e = o[..., 4] / c.N
    print(name, o.shape[:2], "E/N", f(e), "| stored", f(e[:h]), "random", f(e[h:]), f"| var/N {e.var() * c.N:.4f} {took:.0f} s", flush=True)
