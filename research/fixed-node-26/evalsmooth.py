"""python evalsmooth.py weights T(1e-3) seed chains draws: parent energy, forecast at T, then direct run of the dressed state with both estimators"""
import json, sys, time, numpy as np, fn, dress, smooth, jstate as js
t0 = time.time(); z = np.load(sys.argv[1]); T = float(sys.argv[2]) * 1e-3; seed, ch, dr = map(int, sys.argv[3:6]); s = smooth.engine({k: z[k] for k in js.init()}, 30); ref = smooth.engine({k: z["ref_" + k] for k in js.init()}, 30) if "ref_u" in z.files else s; st = .13 if fn.N == 26 else .1
if seed % 2: x = z["x"][np.random.default_rng(seed).choice(len(z["x"]), ch)]; b = 400
else: x = fn.start(ch, seed); b = 3000
xs, o, a = s.vmc(x, seed, b, dr, 20, st); print("parent E %.1f +- %.1f" % fn.mean_se(o[..., 4]), "sd %.0f" % o[..., 4].std(), "R-hat", round(fn.rhat(o[..., 4]), 3), round(fn.rhat(o[..., 0]), 3), "%.0fs" % (time.time() - t0), flush=True)
if T:
    tw = z["D"] if "D" in z.files and z["D"].size else None; q = dress.settings(o, 2, T / 2); q = q if tw is None else [2, tw[0] / 2, *tw[1:]]; xs2, o2, r = dress.direct(s, q + [0., q[1] * 2], xs[:, -1], seed + 5000, 400, dr, 20, st, ref=ref); print("dressed", json.dumps({k: np.round(v, 2).tolist() for k, v in r.items()}), "%.0fs" % (time.time() - t0), flush=True)
    f = fn.denergy(s, q + [0., q[1] * 2], xs2[::4, ::max(1, dr // 6)], 1e-3, 0, ref); d = f[..., 1] - f[..., 2]; print("all directions, %d samples: sd of local energy %.0f, gradient form %.0f, difference of the two means %.1f +- %.1f" % (d.size, f[..., 1].std(), f[..., 2].std(), *fn.mean_se(d)), "%.0fs" % (time.time() - t0))
