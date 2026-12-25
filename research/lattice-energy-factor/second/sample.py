"""Energy of a cell of cells.json, sampled directly: half of the chains from stored configurations, half from random ones.
python sample.py cell samples seed [chains] [burn]"""
import sys, time, numpy as np, hosts, pair, second
c, x, tw, r = hosts.cell(sys.argv[1]); n, s = int(sys.argv[2]), int(sys.argv[3]); C = int(sys.argv[4]) if len(sys.argv) > 4 else 32; B = int(sys.argv[5]) if len(sys.argv) > 5 else 60; t0 = time.time(); h = C // 2; tw[6] = 0
x = np.concatenate([np.concatenate([x] * (h // len(x) + 1))[:h], c.start(C - h, s)]); x, *_ = c.run(x, pair.factor(.2, tw[1], tw[2]), 700 + s, 300, 1, 1, 0); x, o, a, _ = second.run2(c, second.near(c, -1), x, tw, 900 + s, B, n, 2, 1); e = o[..., 4] / c.N; f = lambda y: "%.6f(%.6f)" % pair.mean_se(y)
print(sys.argv[1], "E/N", f(e), "| stored", f(e[:h]), "random", f(e[h:]), "| halves", f(e[:, :n // 2]), f(e[:, n // 2:]), "| forecast %.6f(%.6f)" % (r["forecast"], r["se"]), f"| var/N {e.var()*c.N:.4f} acceptance {a.mean():.3f} {time.time()-t0:.0f} s", flush=True)
