"""python measure2.py state.npz samples_per_chain seed [chains]     direct energy of the second-order state: half the chains from stored configurations, half from random ones"""
import sys, time, numpy as np, pair, cells, second
z = np.load(sys.argv[1]); name = str(z["name"]); L, M, b, J = cells.cell(name); N = L * M; c = pair.Cell(N, b, J, z["f"]); n, s = int(sys.argv[2]), int(sys.argv[3]); C = int(sys.argv[4]) if len(sys.argv) > 4 else 32; tw = np.array(z["tw"], float); tw[6] = 0; t0 = time.time(); nr = second.near(c, -1); h = C // 2
x = np.concatenate([np.concatenate([z["x"]] * (h // len(z["x"]) + 1))[:h], c.start(h, s)]); x, *_ = c.run(x, pair.factor(.2, tw[1], tw[2]), 700 + s, 200, 1, 1, 0); x, o, a, _ = second.run2(c, nr, x, tw, 900 + s, 40, n, 2, 1); e = o[..., 4] / N; f = lambda y: "%.6f(%.6f)" % pair.mean_se(y)
if len(sys.argv) > 5: np.save(sys.argv[5], o)
print(name, "E/N", f(e), "| stored", f(e[:h]), "random", f(e[h:]), "| halves", f(e[:, :n // 2]), f(e[:, n // 2:]), f"| var/N {e.var()*N:.4f} acc {a.mean():.3f} {time.time()-t0:.0f} s", flush=True)
