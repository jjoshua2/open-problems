"""Final kinetic-gap diagnosis summary: distribution stats, tail counts with Poisson errors, robust means with block-bootstrap SE, per-chain spread."""
import numpy as np, glob, os, json
rng = np.random.default_rng(7)
def bank(b):
    fs = sorted(glob.glob(f'blocks_{b}/block_*.npz'))
    z = {k: np.concatenate([np.load(f)[k] for f in fs], 1) for k in ('logpsi', 'eloc', 'kgrad')}
    for k in ('eloc_other', 'kgrad_other', 'logpsi_other'):
        z[k] = np.concatenate([np.load('cross_local/' + b + '_' + os.path.basename(f))[k] for f in fs], 1)
    return z
S = bank('star'); P = bank('pr52')
series = {
 'star_on_star_bank': S['eloc'] - S['kgrad'],
 'pr52_on_star_bank': S['eloc_other'] - S['kgrad_other'],
 'pr52_on_pr52_bank': P['eloc'] - P['kgrad'],
 'star_on_pr52_bank': P['eloc_other'] - P['kgrad_other'],
}
def boot_stat(a, fn, B=2000):
    nb = a.shape[1] // 4; A = a.reshape(a.shape[0], nb, 4)
    return float(np.std([fn(A[:, rng.integers(0, nb, nb)].ravel()) for _ in range(B)]))
def trim(p):
    def f(x):
        lo, hi = np.percentile(x, [p, 100 - p]); return x[(x >= lo) & (x <= hi)].mean()
    return f
out = {}
for nm, a in series.items():
    fl = a.ravel(); n = fl.size
    q = np.percentile(fl, [25, 50, 75])
    r = dict(n=int(n), mean=float(fl.mean()), mean_boot_se=boot_stat(a, np.mean), median=float(q[1]), iqr=[float(q[0]), float(q[2])],
             min=float(fl.min()), max=float(fl.max()))
    for p in (0.5, 1.0, 2.5):
        f = trim(p); r[f'trimmed_{p}pct'] = float(f(fl)); r[f'trimmed_{p}pct_boot_se'] = boot_stat(a, f)
    o = np.argsort(fl)
    for k in (1, 5, 10):
        r[f'mean_without_{k}_most_negative'] = float(np.delete(fl, o[:k]).mean())
    for thr in (-2e4, -5e4, -1e5):
        c = int((fl < thr).sum()); r[f'count_below_{int(thr)}'] = c
        r[f'rate_below_{int(thr)}_per1000'] = [1000 * c / n, 1000 * np.sqrt(c) / n]
        r[f'contribution_below_{int(thr)}'] = float(np.where(fl < thr, fl, 0).sum() / n)
    # chain-mean SE as used earlier
    r['chain_se'] = float(a.mean(1).std(ddof=1) / np.sqrt(a.shape[0]))
    out[nm] = r
print(json.dumps(out, indent=1))
json.dump(out, open('kgap_final.json', 'w'), indent=1)
