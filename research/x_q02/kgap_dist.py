import numpy as np, glob, json
L = 30. * (14 * 4 * np.pi / 3) ** (1 / 3.)
def minnn(x):
    x = x.reshape(-1, 14, 3); out = []
    for cfg in x:
        d = cfg[:, None, :] - cfg[None, :, :]; d -= L * np.round(d / L)
        dd = np.sqrt((d**2).sum(-1)); dd[np.arange(14), np.arange(14)] = np.inf
        out.append(dd.min())
    return np.array(out)
def load(tag):
    fs = sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    z = {k: np.concatenate([np.load(f)[k] for f in fs], 1) for k in ('eloc', 'kgrad', 'logpsi', 'x')}
    z['nb'] = len(fs); return z
res = {}
for tag in ('star', 'pr52'):
    z = load(tag); g = z['eloc'] - z['kgrad']; fl = g.ravel(); n = fl.size
    C = g.shape[0]
    bm = g.mean(1)  # per chain mean
    blk = g.reshape(C, -1, 4).mean(2) if False else None
    q = np.percentile(fl, [0.1, 1, 5, 25, 50, 75, 95, 99, 99.9])
    r = dict(samples=int(n), mean=float(fl.mean()), median=float(np.median(fl)), iqr=[float(q[3]), float(q[5])],
             pct={'0.1': q[0], '1': q[1], '5': q[2], '25': q[3], '50': q[4], '75': q[5], '95': q[6], '99': q[7], '99.9': q[8]},
             min=float(fl.min()), max=float(fl.max()), std=float(fl.std()), skew=float(((fl-fl.mean())**3).mean()/fl.std()**3))
    for p in (0.1, 0.5, 1, 2.5, 5):
        lo, hi = np.percentile(fl, [p, 100 - p]); m = (fl >= lo) & (fl <= hi)
        r[f'trimmed_{p}pct_each_tail'] = float(fl[m].mean())
    for p in (0.1, 0.5, 1, 2.5):
        lo, hi = np.percentile(fl, [p, 100 - p]); r[f'winsor_{p}pct'] = float(np.clip(fl, lo, hi).mean())
    # contribution of extremes
    o = np.argsort(fl)
    for k in (1, 5, 10, 20, 50, 100):
        r[f'mean_without_{k}_most_negative'] = float(np.delete(fl, o[:k]).mean())
        r[f'share_of_sum_from_{k}_most_negative'] = float(fl[o[:k]].sum() / fl.sum()) if fl.sum() != 0 else None
    r['frac_negative'] = float((fl < 0).mean())
    # per-chain
    r['per_chain_mean_min_max'] = [float(bm.min()), float(bm.max())]
    r['per_chain_means'] = [round(float(v), 1) for v in bm]
    # start halves
    r['uniform_mean'] = float(g[0::2].mean()); r['compressed_mean'] = float(g[1::2].mean())
    # block index of extremes
    res[tag] = r
print(json.dumps(res, indent=1))
json.dump(res, open('kgap_dist.json', 'w'), indent=1)
