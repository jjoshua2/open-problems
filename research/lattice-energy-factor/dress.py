"""Multiply a fitted pair state by the factor of its own local energy.
python dress.py forecast host.npz out.json     only the host is sampled: fixes m, q, t and writes the forecast energy
python dress.py direct   host.npz out.json     samples the new state with exactly those numbers and compares
Fixed in advance, from the kagome size test: p = 2 and q = 1.5 x the median of R.  m = the host's energy.  t = the minimum of the reweighted energy."""
import json, sys, time, numpy as np, pair, opt
def load(p): z = np.load(p); k, e = str(z["kind"]), tuple(int(v) for v in z["ext"]); N, b, *_ = opt.cluster(k, e); return pair.Cell(N, b, 1., z["f"]), z["x"], f"{k}-{'x'.join(map(str, e))}_{N}"
def reweigh(o, i): w = o[i][..., 2]**2; return (w * o[i][..., 3]).sum() / w.sum()
def forecast(c, x, seed=11, T=400, burn=100, thin=2, ts=(.1, .15, .2, .25, .3, .35, .4, .45, .5), c0=1.5):
    N = c.N; x, o, a, xs = c.run(x, pair.HOST, seed, burn, T, thin, 0, mode=0); m, se = pair.mean_se(o[..., 0]); q = c0 * float(np.median(o[..., 1])); C = len(x); rows = []
    for t in ts:
        _, o1, _, _ = c.run(x, pair.factor(t, m, q), seed + 1, 0, T // 4, thin, 1, mode=0); e, s = pair.jack(lambda i: reweigh(o1, i), C); w = o1[..., 2]**2; h = pair.jack(lambda i: o1[i][..., 0].mean() - reweigh(o1, i), C); rows.append((t, e / N, s / N, float(w.sum()**2 / (w * w).sum() / w.size), h[0] / N, h[1] / N))
    return dict(host=m / N, host_se=se / N, var_per_site=float(o[..., 0].var() / N), m=float(m), q=q, table=[[float(v) for v in r] for r in rows]), x
if __name__ == "__main__":
    c, x, name = load(sys.argv[2]); N = c.N; t0 = time.time(); x = np.concatenate([x] * (64 // len(x)))[:64]
    if sys.argv[1] == "forecast":
        r, _ = forecast(c, x, T=int(sys.argv[4]) if len(sys.argv) > 4 else 400); k = int(np.argmin([v[1] for v in r["table"]])); t = r["table"][k][0]; r.update(name=name, t=t, forecast_gain=r["table"][k][4], forecast_gain_se=r["table"][k][5], forecast=r["host"] - r["table"][k][4]); json.dump(r, open(sys.argv[3], "w"), indent=1)
        print(name, f"host {r['host']:.6f}({r['host_se']:.6f}) var/N {r['var_per_site']:.4f}\n  t, E/N, se, ESS, gain, se:"); [print("  ", " ".join(f"{v:.5f}" for v in q)) for q in r["table"]]; print(f"  FORECAST t {t}: {r['forecast']:.6f} gain {r['forecast_gain']:.6f}({r['forecast_gain_se']:.6f})  {time.time()-t0:.0f} s")
    else:
        r = json.load(open(sys.argv[3])); T = int(sys.argv[4]) if len(sys.argv) > 4 else 400; x, o, a, _ = c.run(x, pair.factor(r["t"], r["m"], r["q"]), 77, 200, T, 2); e, s = pair.mean_se(o[..., 3]); r.update(direct=e / N, direct_se=s / N, direct_var_per_site=float(o[..., 3].var() / N), samples=int(o[..., 3].size)); json.dump(r, open(sys.argv[3], "w"), indent=1)
        print(name, f"direct {e/N:.6f}({s/N:.6f}) gain {r['host']-e/N:.6f}  forecast {r['forecast_gain']:.6f}({r['forecast_gain_se']:.6f})  var/N {r['direct_var_per_site']:.4f} acc {a.mean():.3f}  {time.time()-t0:.0f} s")
