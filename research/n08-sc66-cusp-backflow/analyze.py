from common import *
import sys, glob
rs = int(sys.argv[1]); drop = int(sys.argv[2]) if len(sys.argv) > 2 else 0
apply, p, L = load_state(rs)
def rhat(chains):  # chains: (n, m) samples x chains, split R-hat
    n, m = chains.shape
    if n < 4: return float("nan")
    h = n // 2
    c = np.concatenate([chains[:h], chains[h:2 * h]], 1)
    n = h; m = c.shape[1]
    W = c.var(0, ddof=1).mean(); B = n * c.mean(0).var(ddof=1)
    return float(np.sqrt(((n - 1) / n * W + B / n) / W))
def minnn(X):
    r = X.reshape(-1, N, 3)
    d = r[:, :, None, :] - r[:, None, :, :]
    d -= L * np.round(d / L)
    dist = np.sqrt((d ** 2).sum(-1)) + np.eye(N)[None] * 1e9
    return dist.min((1, 2))
def load_run(run):
    fs = sorted(glob.glob(f"eval/rs{rs}/{run}_block*.npz"))
    fs = [f for f in fs if int(f.split("block")[-1][:4]) >= drop]
    if not fs: return None, 0
    zs = [np.load(f) for f in fs]
    keys = set.intersection(*[set(z.files) for z in zs])
    out = {k: np.concatenate([z[k] for z in zs]) for k in keys}
    out["nblocks"] = len(fs)
    out["shape_blocks"] = len(fs)
    return out, len(fs)
def chain_view(a, nch=32):
    # stored flat sweep-major: (blocks*sweeps*chains). We saved X as (sweeps, chains, ...) flattened -> reshape
    return a.reshape(-1, nch)
res = {"rs": rs, "drop_blocks": drop}
states = ["base", "proj"] + sorted({os.path.basename(f)[len(f"params/rs{rs}_"):-4] for f in glob.glob(f"params/rs{rs}_refit_step*.npz")})
runs = sorted({os.path.basename(f).rsplit("_block", 1)[0] for f in glob.glob(f"eval/rs{rs}/*.npz")})
for run in runs:
    D, nb = load_run(run)
    if D is None: continue
    X = D["X"]
    nn = minnn(X)
    rr = {"blocks_evaluated": nb, "nsamples": len(X), "min_nn_min": float(nn.min()), "min_nn_q01": float(np.quantile(nn, .01)), "min_nn_median": float(np.median(nn))}
    for s in states:
        if f"E_{s}" not in D: continue
        E = D[f"E_{s}"] / N * 1e6
        rr[s] = dict(E_uHa_per_e=float(E.mean()), se_naive=float(E.std(ddof=1) / np.sqrt(len(E))),
                     rhat_E=rhat(chain_view(E)), rhat_lp=rhat(chain_view(D[f"lp_{s}"])),
                     Tlap_mean=float(D[f"T_lap_{s}"].mean() / N), Tgrad_mean=float(D[f"T_grad_{s}"].mean() / N))
        tl, tg = D[f"T_lap_{s}"] / N, D[f"T_grad_{s}"] / N
        rr[s]["kinetic_balance_uHa_per_e"] = float((tl.mean() - tg.mean()) * 1e6)
        rr[s]["kinetic_balance_se"] = float((tl - tg).std(ddof=1) / np.sqrt(len(tl)) * 1e6)
    # reweighting from this run's sampling distribution to other states
    samp = run.split("_")[1]   # state that generated the samples
    if f"lp_{samp}" in D:
        for s in states:
            if s == samp or f"lp_{s}" not in D: continue
            lw = 2 * (D[f"lp_{s}"] - D[f"lp_{samp}"]); lw -= lw.max()
            w = np.exp(lw); ess = w.sum() ** 2 / np.sum(w ** 2)
            wn = w / w.sum()
            Er = np.sum(wn * D[f"E_{s}"]) / N * 1e6
            Eb = np.sum(wn * D[f"E_{samp}"]) / N * 1e6   # same weights, paired
            # bootstrap over samples
            rng = np.random.default_rng(0); bs = []
            for _ in range(200):
                ii = rng.integers(0, len(w), len(w))
                ww = w[ii]; ww = ww / ww.sum()
                bs.append((np.sum(ww * D[f"E_{s}"][ii]) - np.sum(ww * D[f"E_{samp}"][ii])) / N * 1e6)
            rr[f"rw_{samp}_to_{s}"] = dict(E_s=float(Er), E_samp_sameweights=float(Eb), diff_s_minus_samp=float(Er - Eb), boot_se=float(np.std(bs)), ess=float(ess), ess_frac=float(ess / len(w)),
                                          direct_diff_mean=float((D[f"E_{s}"] - D[f"E_{samp}"]).mean() / N * 1e6))
    # paired per-sample differences on this run's samples
    for s in states:
        if s != "base" and f"E_{s}" in D and "E_base" in D:
            d = (D[f"E_{s}"] - D["E_base"]) / N * 1e6
            rr[f"paired_{s}_minus_base"] = dict(mean=float(d.mean()), se_naive=float(d.std(ddof=1) / np.sqrt(len(d))), rhat=rhat(chain_view(d)), median=float(np.median(d)))
    res[run] = rr
print(json.dumps(res, indent=1))
json.dump(res, open(f"results_analysis_rs{rs}.json", "w"), indent=1)
