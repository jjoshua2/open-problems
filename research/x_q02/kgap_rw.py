"""Kinetic gap of each state on its own bank and reweighted onto the other bank; tail counts of each state's gap on each bank."""
import numpy as np, glob, os, json
def bank(b):
    fs = sorted(glob.glob(f'blocks_{b}/block_*.npz'))
    z = {k: np.concatenate([np.load(f)[k] for f in fs], 1) for k in ('logpsi', 'eloc', 'kgrad')}
    for k in ('eloc_other', 'kgrad_other', 'logpsi_other'):
        z[k] = np.concatenate([np.load('cross_local/' + b + '_' + os.path.basename(f))[k] for f in fs], 1)
    return z, len(fs)
def bse(vals):  # block bootstrap over axis 1 groups of 4
    pass
out = {}
S, ns = bank('star'); P, npr = bank('pr52')
# star bank: sampled star, other = pr52
w_to_pr = np.exp(2 * (S['logpsi_other'] - S['logpsi']))   # weight pr52/star on star samples -> PR52 distribution
w_to_st = np.exp(2 * (P['logpsi_other'] - P['logpsi']))   # star/pr52 on pr52 samples -> star distribution
def wm(w, a): return float((w * a).sum() / w.sum())
def ess(w): return float(w.sum()**2 / (w**2).sum() / w.size)
gapS_on_star = S['eloc'] - S['kgrad']
gapP_on_star = S['eloc_other'] - S['kgrad_other']
gapP_on_pr = P['eloc'] - P['kgrad']
gapS_on_pr = P['eloc_other'] - P['kgrad_other']
res = dict(
  star_gap_own=float(gapS_on_star.mean()),
  star_gap_reweighted_from_pr52=wm(w_to_st, gapS_on_pr),
  pr52_gap_own=float(gapP_on_pr.mean()),
  pr52_gap_reweighted_from_star=wm(w_to_pr, gapP_on_star),
  ess_star_to_pr52=ess(w_to_pr), ess_pr52_to_star=ess(w_to_st),
)
# tail counts per 1000 samples
for thr in (-1e4, -2e4, -5e4, -1e5):
    res[f'star_gap_below_{int(thr)}_per1000_on_star_bank'] = float(1000 * (gapS_on_star < thr).mean())
    res[f'star_gap_below_{int(thr)}_per1000_on_pr52_bank_unweighted'] = float(1000 * (gapS_on_pr < thr).mean())
    res[f'star_gap_below_{int(thr)}_per1000_on_pr52_bank_reweighted'] = float(1000 * (w_to_st * (gapS_on_pr < thr)).sum() / w_to_st.sum())
    res[f'pr52_gap_below_{int(thr)}_per1000_on_pr52_bank'] = float(1000 * (gapP_on_pr < thr).mean())
    res[f'pr52_gap_below_{int(thr)}_per1000_on_star_bank_unweighted'] = float(1000 * (gapP_on_star < thr).mean())
# contribution of tail to means
for thr in (-2e4, -5e4):
    res[f'star_tail_contrib_below_{int(thr)}_own'] = float(np.where(gapS_on_star < thr, gapS_on_star, 0).sum() / gapS_on_star.size)
    res[f'star_tail_contrib_below_{int(thr)}_rw'] = float((w_to_st * np.where(gapS_on_pr < thr, gapS_on_pr, 0)).sum() / w_to_st.sum())
# robust versions: winsorized at pooled percentiles of the star gap on its own bank
for p in (0.5, 1.0):
    lo, hi = np.percentile(gapS_on_star, [p, 100 - p])
    res[f'star_gap_winsor{p}_own'] = float(np.clip(gapS_on_star, lo, hi).mean())
    res[f'star_gap_winsor{p}_rw'] = wm(w_to_st, np.clip(gapS_on_pr, lo, hi))
    lo, hi = np.percentile(gapP_on_pr, [p, 100 - p])
    res[f'pr52_gap_winsor{p}_own'] = float(np.clip(gapP_on_pr, lo, hi).mean())
    res[f'pr52_gap_winsor{p}_rw'] = wm(w_to_pr, np.clip(gapP_on_star, lo, hi))
res['star_gap_median_own'] = float(np.median(gapS_on_star)); res['star_gap_median_pr52bank'] = float(np.median(gapS_on_pr))
# weights at the extreme star-gap configs on the pr52 bank: are extreme configs downweighted?
o = np.argsort(gapS_on_pr.ravel())[:10]
res['pr52bank_weights_at_10_worst_star_gaps'] = [round(float(v), 3) for v in (w_to_st.ravel() / w_to_st.mean())[o]]
res['pr52bank_10_worst_star_gaps'] = [round(float(v)) for v in gapS_on_pr.ravel()[o]]
# block bootstrap SE of reweighted star gap and own gaps
rng = np.random.default_rng(3)
def boot_rw(w, a, B=3000):
    nb = w.shape[1] // 4
    W = w.reshape(w.shape[0], nb, 4); A = a.reshape(a.shape[0], nb, 4)
    est = []
    for _ in range(B):
        idx = rng.integers(0, nb, nb)
        est.append((W[:, idx] * A[:, idx]).sum() / W[:, idx].sum())
    return float(np.std(est))
def boot_mean(a, B=3000):
    nb = a.shape[1] // 4; A = a.reshape(a.shape[0], nb, 4)
    return float(np.std([A[:, rng.integers(0, nb, nb)].mean() for _ in range(B)]))
res['se_boot'] = dict(star_gap_own=boot_mean(gapS_on_star), star_gap_rw=boot_rw(w_to_st, gapS_on_pr), pr52_gap_own=boot_mean(gapP_on_pr), pr52_gap_rw=boot_rw(w_to_pr, gapP_on_star))
# difference own - reweighted for star, paired bootstrap not possible (different banks): combine
d = res['star_gap_own'] - res['star_gap_reweighted_from_pr52']
res['star_own_minus_rw'] = [d, float(np.hypot(res['se_boot']['star_gap_own'], res['se_boot']['star_gap_rw']))]
print(json.dumps(res, indent=1))
json.dump(res, open('kgap_rw.json', 'w'), indent=1)
