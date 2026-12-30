"""python long_sum.py state.npz numbers.json seed out.npz stop [chunk]     long direct sampling of the sum with its second-order factor, saved after every chunk and resumed from the file.
32 chains, half from stored configurations and half from random ones.  stop: time in UTC, such as 2026-12-31T05:00:00"""
import datetime as D, json, os, sys, time, numpy as np, sum2, pair
src, num, s, out = sys.argv[1], json.load(open(sys.argv[2])), int(sys.argv[3]), sys.argv[4]; stop = D.datetime.fromisoformat(sys.argv[5] + "+00:00").timestamp(); n = int(sys.argv[6]) if len(sys.argv) > 6 else 2; c, G, x = sum2.load(src); tw = [num[k] for k in ("t", "m", "q", "s", "w", "k")]; took = 0
if os.path.exists(out): z = np.load(out); x, o, k = z["x"], z["o"], int(z["k"]); sum2.setup(c, G, tw)
else:
    x = np.concatenate([x[:16], c.start(16, s)]); sum2.setup(c, G, (0, 0, 1, 0, 0, 1)); x, *_ = sum2.sample(c, x, 10**6 * s, 300, 1, 1, 0, mode=0); sum2.setup(c, G, tw); x, *_ = sum2.sample(c, x, 10**6 * s + 1, 60, 1, 2, 0); o, k = np.empty((32, 0, 5)), 1
print(src, "numbers", np.round(tw, 4), "forecast", num.get("forecast"), num.get("se"), D.datetime.now(D.timezone.utc).isoformat(timespec="seconds"), flush=True); f = lambda y: "%.6f(%.6f)" % pair.mean_se(y)
while time.time() + 1.2 * took < stop:
    t0 = time.time(); k += 1; x, p, *_ = sum2.sample(c, x, 10**6 * s + k, 0, n, 2); o = np.concatenate([o, p], 1); np.savez(out + ".tmp.npz", x=x, o=o, k=k); os.replace(out + ".tmp.npz", out); took = time.time() - t0; e = o[..., 4] / c.N
    print(o.shape[:2], "E/N", f(e), "| stored", f(e[:16]), "random", f(e[16:]), f"| var/N {e.var() * c.N:.4f} {took:.0f} s", flush=True)
