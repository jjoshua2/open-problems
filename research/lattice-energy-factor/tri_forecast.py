"""python tri_forecast.py forecast|direct L samples out.json starts.npz [t]     the untrained Dirac state on the triangular L x L cell, J2 = 0.125, with the factor"""
import sys, json, time, numpy as np, tri, pair, dress
what, L, T, out, xs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]; t0 = time.time()
if what == "forecast":
    c, x = tri.warm(L, L, .125, 32, 1); r, x = dress.forecast(c, x, T=T, burn=60, ts=(.15, .2, .25, .3, .35, .4)); k = int(np.argmin([v[1] for v in r["table"]])); np.savez(xs, x=x)
    r.update(name=f"triangular-{L}x{L}_J2=0.125", t=r["table"][k][0], forecast_gain=r["table"][k][4], forecast_gain_se=r["table"][k][5], forecast=r["host"] - r["table"][k][4]); print(json.dumps(r))
else:
    r = json.load(open(out)); t = float(sys.argv[6]) if len(sys.argv) > 6 else r["t"]; c, _ = tri.dirac(L, L, .125); x, o, a, _ = c.run(np.load(xs)["x"], pair.factor(t, r["m"], r["q"]), 5, 60, T, 2); e = o[..., 3] / c.N
    v, s = pair.mean_se(e); r[f"direct_t{t}"] = dict(energy=v, se=s, gain=r["host"] - v, halves=[float(e[:, :T // 2].mean()), float(e[:, T // 2:].mean())]); print(t, r[f"direct_t{t}"])
json.dump(r, open(out, "w"), indent=1)
