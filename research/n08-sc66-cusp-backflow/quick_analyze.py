from common import *
import glob
def minnn(X, L):
    r = X.reshape(-1, N, 3)
    d = r[:, :, None, :] - r[:, None, :, :]
    d -= L * np.round(d / L)
    dist = np.sqrt((d ** 2).sum(-1)) + np.eye(N)[None] * 1e9
    return dist.min((1, 2))
out = {}
for rs in (1, 5):
    L = (N * 4 * np.pi / 3) ** (1 / 3) * rs
    R = {}
    for f in sorted(glob.glob(f"quick/rs{rs}_*.npz")):
        run = os.path.basename(f).split("_d")[0]
        z = np.load(f)
        Eb, Ep = z["E_base"] / N * 1e6, z["E_proj"] / N * 1e6
        d = Ep - Eb
        # reweight this run's samples (sampled from 'samp') to the other state
        samp = run.split("_")[1]
        other = "proj" if samp == "base" else "base"
        lw = 2 * (z[f"lp_{other}"] - z[f"lp_{samp}"]); lw -= lw.max(); w = np.exp(lw)
        ess = w.sum() ** 2 / np.sum(w ** 2); wn = w / w.sum()
        rng = np.random.default_rng(1); bs_s, bs_o = [], []
        n = len(w)
        for _ in range(400):
            ii = rng.integers(0, n, n)
            bs_s.append(z[f"E_{samp}"][ii].mean() / N * 1e6)
            ww = w[ii]; ww /= ww.sum()
            bs_o.append(np.sum(ww * z[f"E_{other}"][ii]) / N * 1e6)
        nn = minnn(z["X"], L)
        tl_b, tg_b = z["T_lap_base"] / N, z["T_grad_base"] / N
        tl_p, tg_p = z["T_lap_proj"] / N, z["T_grad_proj"] / N
        R[run] = dict(n=n, nblocks_available=int(z["nblocks"]),
            E_samp_uHa_per_e=float(z[f"E_{samp}"].mean() / N * 1e6), E_samp_se=float(z[f"E_{samp}"].std(ddof=1) / np.sqrt(n) / N * 1e6),
            E_other_reweighted_uHa_per_e=float(np.sum(wn * z[f"E_{other}"]) / N * 1e6),
            paired_local_diff_proj_minus_base=float(d.mean()), paired_local_diff_se=float(d.std(ddof=1) / np.sqrt(n)),
            rw_diff_other_minus_samp=float(np.sum(wn * z[f"E_{other}"]) / N * 1e6 - z[f"E_{samp}"].mean() / N * 1e6),
            ess=float(ess), ess_frac=float(ess / n),
            kinetic_balance_base_uHa_per_e=float((tl_b.mean() - tg_b.mean()) * 1e6), kinetic_balance_base_se=float((tl_b - tg_b).std(ddof=1) / np.sqrt(n) * 1e6),
            kinetic_balance_proj_uHa_per_e=float((tl_p.mean() - tg_p.mean()) * 1e6), kinetic_balance_proj_se=float((tl_p - tg_p).std(ddof=1) / np.sqrt(n) * 1e6),
            min_nn_min=float(nn.min()), min_nn_q01=float(np.quantile(nn, 0.01)), min_nn_median=float(np.median(nn)),
            boot_E_samp=bs_s, boot_E_other=bs_o)
    # combine: energy of base and proj, each from its own runs (uniform+compressed), difference proj - base
    if R:
        def est(state):
            vals, ses = [], []
            for run, v in R.items():
                samp = run.split("_")[1]
                if samp == state:
                    vals.append(v["E_samp_uHa_per_e"]); ses.append(v["E_samp_se"])
                else:
                    vals.append(v["E_other_reweighted_uHa_per_e"]); ses.append(float(np.std(v["boot_E_other"])))
            vals, ses = np.array(vals), np.array(ses)
            wgt = 1 / ses ** 2
            return float(np.sum(wgt * vals) / wgt.sum()), float(1 / np.sqrt(wgt.sum())), vals.tolist(), ses.tolist()
        eb = est("base"); ep = est("proj")
        R["combined"] = dict(E_base=eb[0], se_base=eb[1], base_estimates=eb[2], base_ses=eb[3], E_proj=ep[0], se_proj=ep[1], proj_estimates=ep[2], proj_ses=ep[3],
                             diff_proj_minus_base=ep[0] - eb[0], diff_se=float(np.hypot(eb[1], ep[1])))
        # direct-only combination: base energy from base-sampled runs, proj from proj-sampled runs
        def direct(state):
            vals = [v["E_samp_uHa_per_e"] for run, v in R.items() if run != "combined" and run.split("_")[1] == state]
            ses = [v["E_samp_se"] for run, v in R.items() if run != "combined" and run.split("_")[1] == state]
            vals, ses = np.array(vals), np.array(ses); wgt = 1 / ses ** 2
            return float(np.sum(wgt * vals) / wgt.sum()), float(1 / np.sqrt(wgt.sum())), vals.tolist()
        db = direct("base"); dp = direct("proj")
        R["direct_only"] = dict(E_base=db[0], se_base=db[1], base_by_start=db[2], E_proj=dp[0], se_proj=dp[1], proj_by_start=dp[2], diff_proj_minus_base=dp[0] - db[0], diff_se=float(np.hypot(db[1], dp[1])))
        for v in R.values():
            if isinstance(v, dict):
                v.pop("boot_E_samp", None); v.pop("boot_E_other", None)
    out[rs] = R
print(json.dumps(out, indent=1))
json.dump(out, open("results_paired.json", "w"), indent=1)
