# Summaries for constrained-refit states vs baseline / projection on scored configurations.
import numpy as np, glob, json
N = 66; out = {}
for f in sorted(glob.glob("quick/multi_rs5_*refit4-refit.npz")):
    z = np.load(f); run = f.split("multi_")[1].split("_d")[0]; samp = run.split("_")[1]; n = len(z["X"]); rr = {"n": n}
    for s in ("base", "proj", "refit4", "refit"):
        E = z["E_" + s] / N * 1e6
        rr[s] = dict(E_mean=float(E.mean()), se=float(E.std(ddof=1) / np.sqrt(n)), E_median=float(np.median(E)),
                     kb_mean=float(((z["T_lap_" + s] - z["T_grad_" + s]) / N * 1e6).mean()),
                     kb_median=float(np.median((z["T_lap_" + s] - z["T_grad_" + s]) / N * 1e6)))
        if s != samp:
            lw = 2 * (z["lp_" + s] - z["lp_" + samp]); lw -= lw.max(); w = np.exp(lw); w /= w.sum()
            Erw = float(np.sum(w * E)); rng = np.random.default_rng(3)
            bs = []
            for _ in range(400):
                ii = rng.integers(0, n, n); ww = w[ii] / w[ii].sum(); bs.append(np.sum(ww * E[ii]))
            rr[s].update(E_rw_from_samples=Erw, E_rw_se=float(np.std(bs)), ess_frac=float(1 / np.sum(w ** 2) / n))
        for b in ("base", "proj"):
            if s != b:
                d = (z["E_" + s] - z["E_" + b]) / N * 1e6
                rr[s]["paired_minus_" + b] = [float(d.mean()), float(d.std(ddof=1) / np.sqrt(n)), float(np.median(d))]
    out[run] = rr
print(json.dumps(out, indent=1))
json.dump(out, open("results_refit_eval_rs5.json", "w"), indent=1)
