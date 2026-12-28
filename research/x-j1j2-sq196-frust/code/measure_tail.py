"""Measure a tail-safe variant of the second-order state.
python measure_tail.py state.npz samples_per_chain seed chains out.npy [floor_c]
Environment: POLY (default 1), TANHCAP (optional), LIB (optional .so path).
floor_c, if given, sets tw[6] = c so the sampled and measured state is sqrt(F^2 + c^2).
Half the chains start from stored configurations, half from random ones.
"""
import sys, time, os, ctypes, numpy as np
import pair
lib = os.environ.get("LIB")
if lib:
    new = ctypes.CDLL(os.path.abspath(lib))
    old = pair._l
    for name in ("run", "probe", "derivs", "derivs_full", "run2", "table2", "energy_couplings", "dense_kernel"):
        src = getattr(old, name, None)
        dst = getattr(new, name, None)
        if src is not None and dst is not None and hasattr(src, "argtypes"):
            dst.argtypes = src.argtypes
            if hasattr(src, "restype"):
                dst.restype = src.restype
    pair._l = new
import second
if lib:
    second._l = pair._l
import cells

z = np.load(sys.argv[1]); name = str(z["name"]); L, M, b, J = cells.cell(name); N = L * M
c = pair.Cell(N, b, J, z["f"]); n, s = int(sys.argv[2]), int(sys.argv[3]); C = int(sys.argv[4])
tw = np.array(z["tw"], float)
tw[6] = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
t0 = time.time(); nr = second.near(c, -1); h = C // 2
x = np.concatenate([np.concatenate([z["x"]] * (h // len(z["x"]) + 1))[:h], c.start(h, s)])
x, *_ = c.run(x, pair.factor(.2, tw[1], tw[2]), 700 + s, 200, 1, 1, 0)
x, o, a, _ = second.run2(c, nr, x, tw, 900 + s, 40, n, 2, 1)
np.save(sys.argv[5], o)
e = o[..., 4] / N; flat = e.ravel()
def hill(v, k):
    y = np.sort(np.abs(v - np.median(v)))[::-1]
    if k >= len(y) or y[k] == 0:
        return float("inf")
    den = np.mean(np.log(y[:k] / y[k]))
    return float("inf") if den == 0 else 1 / den
def hs(v):
    v = np.asarray(v).ravel()
    return hill(v, max(1, int(np.sqrt(len(v))))), hill(v, max(1, len(v)//100))
f = lambda y: "%.6f(%.6f)" % pair.mean_se(y)
med = np.median(flat)
spikes = int(np.sum(np.abs(flat - med) > 0.5))
hs_all = hs(flat); hs_st = hs(e[:h]); hs_rd = hs(e[h:])
print(name, "POLY", os.environ.get("POLY", "1"), "TANHCAP", os.environ.get("TANHCAP", "none"), "floor", tw[6],
      "seed", s, "E/N", f(e), "| stored", f(e[:h]), "random", f(e[h:]),
      "| halves", f(e[:, :n // 2]), f(e[:, n // 2:]),
      "| hill(sqrt n) %.2f hill(1%%) %.2f" % hs_all,
      "| stored hill %.2f/%.2f random hill %.2f/%.2f" % (hs_st + hs_rd),
      "| var/N %.4f spikes(|dE|>0.5) %d min %.4f max %.4f acc %.3f %.0f s" % (
          float(e.var()*N), spikes, float(flat.min()), float(flat.max()), float(a.mean()), time.time()-t0), flush=True)
