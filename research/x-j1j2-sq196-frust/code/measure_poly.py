"""python measure_poly.py state.npz samples_per_chain seed chains out.npy
Direct energy of the second-order state, with POLY read from the environment by libpair.so.
Half the chains start from stored configurations, half from random ones."""
import sys, time, os, numpy as np, pair, cells, second
z = np.load(sys.argv[1]); name = str(z["name"]); L, M, b, J = cells.cell(name); N = L * M
c = pair.Cell(N, b, J, z["f"]); n, s = int(sys.argv[2]), int(sys.argv[3]); C = int(sys.argv[4]); tw = np.array(z["tw"], float); tw[6] = 0
t0 = time.time(); nr = second.near(c, -1); h = C // 2
x = np.concatenate([np.concatenate([z["x"]] * (h // len(z["x"]) + 1))[:h], c.start(h, s)])
x, *_ = c.run(x, pair.factor(.2, tw[1], tw[2]), 700 + s, 200, 1, 1, 0)
x, o, a, _ = second.run2(c, nr, x, tw, 900 + s, 40, n, 2, 1)
np.save(sys.argv[5], o)
e = o[..., 4] / N; flat = e.ravel()
def hill(v, k):
    y = np.sort(np.abs(v - np.median(v)))[::-1]
    return 1 / np.mean(np.log(y[:k] / y[k]))
f = lambda y: "%.6f(%.6f)" % pair.mean_se(y)
print(name, "POLY", os.environ.get("POLY", "1"), "seed", s, "E/N", f(e), "| stored", f(e[:h]), "random", f(e[h:]), "| halves", f(e[:, :n // 2]), f(e[:, n // 2:]),
      "| hill(sqrt n) %.2f hill(1%%) %.2f" % (hill(flat, int(np.sqrt(len(flat)))), hill(flat, max(1, len(flat)//100))),
      "| var/N %.4f acc %.3f %.0f s" % (e.var()*N, a.mean(), time.time()-t0), flush=True)
