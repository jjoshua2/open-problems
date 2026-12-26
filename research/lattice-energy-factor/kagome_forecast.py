"""python kagome_forecast.py forecast|direct L out.json starts.npz [t]     the untrained Dirac state on kagome L x L with the factor: numbers and forecast from the host alone, then direct sampling"""
import sys, json, time, numpy as np, pair, dress, kagome_start
what, L, out, xs = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]; t0 = time.time()
if what == "forecast":
    c, x = kagome_start.warm(L, L, 32, 3); r, x = dress.forecast(c, x, T=80, burn=40, ts=(.2, .3, .4)); k = int(np.argmin([v[1] for v in r["table"]])); r.update(name=f"kagome-{L}x{L}_{c.N}", t=r["table"][k][0], forecast_gain=r["table"][k][4], forecast_gain_se=r["table"][k][5], forecast=r["host"] - r["table"][k][4]); np.savez(xs, x=x)
else:
    c = pair.dirac(L, L); x = np.load(xs)["x"]; r = json.load(open(out)); t = float(sys.argv[5]) if len(sys.argv) > 5 else r["t"]; x, o, a, _ = c.run(x, pair.factor(t, r["m"], r["q"]), 77, 60, 60, 2); e = o[..., 3] / c.N; v, s = pair.mean_se(e); r[f"direct_t{t}"] = dict(energy=v, se=s, gain=r["host"] - v, halves=[pair.mean_se(e[:, :30]), pair.mean_se(e[:, 30:])], var_per_site=float(o[..., 3].var() / c.N), acceptance=float(a.mean()), samples=int(e.size)); print(t, r[f"direct_t{t}"], f"{time.time()-t0:.0f} s")
json.dump(r, open(out, "w"), indent=1)
