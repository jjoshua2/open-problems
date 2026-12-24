# Analysis of quick/multi_*.npz: direct and bidirectional reweighted differences, ESS, R-hat, kinetic balance, crowding.
# usage: analyze_multi.py rs
from common import *
import glob, sys
rs = int(sys.argv[1])
L = (N * 4 * np.pi / 3) ** (1 / 3) * rs
def rhat(c):
    n, m = c.shape
    if n < 4: return float("nan")
    h = n // 2
    c = np.concatenate([c[:h], c[h:2 * h]], 1); n = h
    W = c.var(0, ddof=1).mean(); B = n * c.mean(0).var(ddof=1)
    return float(np.sqrt(((n - 1) / n * W + B / n) / W))
def minnn(X):
    r = X.reshape(-1, N, 3)
    d = r[:, :, None, :] - r[:, None, :, :]
    d -= L * np.round(d / L)
    dist = np.sqrt((d ** 2).sum(-1)) + np.eye(N)[None] * 1e9
    return dist.min((1, 2))
def boot_rw(Ea, Eb, lpa, lpb, nboot=400, seed=1):
    """reweighted estimate of <E_b> - <E_a> from samples of a; returns diff, boot se, ess"""
    lw = 2 * (lpb - lpa); lw -= lw.max(); w = np.exp(lw)
    ess = w.sum() ** 2 / np.sum(w ** 2)
    f = lambda ii: (lambda ww: np.sum(ww * Eb[ii]) - np.sum(ww * Ea[ii]))(w[ii] / w[ii].sum())
    est = np.sum(w * Eb) / w.sum() - np.sum(w * Ea) / w.sum()
    rng = np.random.default_rng(seed); n = len(w)
    bs = [f(rng.integers(0, n, n)) for _ in range(nboot)]
    return est / N * 1e6, float(np.std(bs)) / N * 1e6, ess
files = sorted(glob.glob(f"quick/multi_rs{rs}_*.npz"))
# keep, per run, the file with most samples of the latest tag set
runs = {}
for f in files:
    run = os.path.basename(f)[len("multi_"):].split("_d")[0]
    runs.setdefault(run, []).append(f)
res = {"rs": rs}
store = {}
for run, fs in runs.items():
    f = max(fs, key=lambda g: (os.path.getmtime(g)))
    z = dict(np.load(f)); store[run] = z
    states = sorted({k[2:] for k in z if k.startswith("E_")})
    samp = run.split("_")[1]
    X = z["X"]; n = len(X); nn = minnn(X)
    rr = dict(file=os.path.basename(f), n=n, blocks_used=int(z["nblocks"]), first_block=int(z["nblocks_first"]),
              min_nn_min=float(nn.min()), min_nn_q01=float(np.quantile(nn, .01)), min_nn_median=float(np.median(nn)))
    for s in states:
        E = z[f"E_{s}"] / N * 1e6
        tl, tg = z[f"T_lap_{s}"] / N, z[f"T_grad_{s}"] / N
        rr[s] = dict(E_uHa_per_e=float(E.mean()), se=float(E.std(ddof=1) / np.sqrt(n)),
                     rhat_E=rhat(E.reshape(-1, 32)), rhat_lp=rhat(z[f"lp_{s}"].reshape(-1, 32)),
                     kinetic_balance_uHa_per_e=float((tl.mean() - tg.mean()) * 1e6),
                     kinetic_balance_se=float((tl - tg).std(ddof=1) / np.sqrt(n) * 1e6))
    for s in states:
        if s == "base": continue
        d = (z[f"E_{s}"] - z["E_base"]) / N * 1e6
        rr[f"paired_local_{s}_minus_base"] = dict(mean=float(d.mean()), se=float(d.std(ddof=1) / np.sqrt(n)), rhat=rhat(d.reshape(-1, 32)))
        if samp in (s, "base"):
            other = "base" if samp == s else s
            diff, se, ess = boot_rw(z[f"E_{samp}"], z[f"E_{other}"], z[f"lp_{samp}"], z[f"lp_{other}"])
            rr[f"rw_{samp}_to_{other}"] = dict(diff_other_minus_samp=diff, boot_se=se, ess=float(ess), ess_frac=float(ess / n))
    res[run] = rr
# combined estimates for each state vs base
states = sorted({k[2:] for z in store.values() for k in z if k.startswith("E_")})
comb = {}
for s in states:
    if s == "base": continue
    def est(state, use_rw=True):
        vals, ses = [], []
        for run, z in store.items():
            samp = run.split("_")[1]
            if samp not in ("base", s): continue
            n = len(z["X"])
            if samp == state:
                vals.append(z[f"E_{state}"].mean() / N * 1e6); ses.append(z[f"E_{state}"].std(ddof=1) / np.sqrt(n) / N * 1e6)
            elif use_rw:
                lw = 2 * (z[f"lp_{state}"] - z[f"lp_{samp}"]); lw -= lw.max(); w = np.exp(lw); w /= w.sum()
                rng = np.random.default_rng(2); bs = []
                for _ in range(400):
                    ii = rng.integers(0, n, n); ww = w[ii] / w[ii].sum(); bs.append(np.sum(ww * z[f"E_{state}"][ii]) / N * 1e6)
                vals.append(np.sum(w * z[f"E_{state}"]) / N * 1e6); ses.append(float(np.std(bs)))
        vals, ses = np.array(vals), np.array(ses); wgt = 1 / ses ** 2
        return float(np.sum(wgt * vals) / wgt.sum()), float(1 / np.sqrt(wgt.sum())), vals.round(1).tolist(), ses.round(1).tolist()
    eb = est("base"); es = est(s)
    db = est("base", False); ds = est(s, False)
    comb[f"{s}_minus_base"] = dict(combined_diff=es[0] - eb[0], combined_se=float(np.hypot(eb[1], es[1])),
        E_base=eb[0], se_base=eb[1], base_estimates=eb[2], base_ses=eb[3], E_state=es[0], se_state=es[1], state_estimates=es[2], state_ses=es[3],
        direct_diff=ds[0] - db[0], direct_se=float(np.hypot(db[1], ds[1])), direct_base_by_start=db[2], direct_state_by_start=ds[2])
res["combined"] = comb
print(json.dumps(res, indent=1))
json.dump(res, open(f"results_multi_rs{rs}.json", "w"), indent=1)
