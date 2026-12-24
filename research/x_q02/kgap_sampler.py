"""Sampler comparison near the kinetic-gap tail: acceptance, repeated configs (rejected moves), low log|psi|, g2 proxy."""
import numpy as np, glob, json
res = {}
for tag in ('star', 'pr52'):
    fs = sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    Z = [np.load(f) for f in fs]
    e = np.concatenate([z['eloc'] for z in Z], 1); k = np.concatenate([z['kgrad'] for z in Z], 1)
    lp = np.concatenate([z['logpsi'] for z in Z], 1); x = np.concatenate([z['x'] for z in Z], 1)
    acc = np.array([z['acc'] for z in Z])  # blocks x chains
    g = e - k
    # g2 from kgrad = 1e6/N (V + 0.5 g2); V stored
    V = np.concatenate([z['V'] for z in Z], 1)
    g2 = 2 * (k * 14 / 1e6 - V)
    C, T = g.shape
    # repeated configurations along the stored sequence (a stored config equal to the previous stored one means all stride proposals were rejected)
    same = np.zeros((C, T), bool)
    same[:, 1:] = (np.abs(x[:, 1:] - x[:, :-1]).max(-1) == 0)
    r = dict(acc_mean=float(acc.mean()), acc_per_chain=[round(float(v), 3) for v in acc.mean(0)],
             repeated_stored_fraction=float(same[:, 1:].mean()),
             g2_percentiles=[float(v) for v in np.percentile(g2, [50, 99, 99.9, 100])],
             logpsi_percentiles=[float(v) for v in np.percentile(lp, [0, 0.1, 1, 50])])
    for thr in (-1e4, -2e4, -5e4):
        m = g < thr
        r[f'count_gap_below_{int(thr)}'] = int(m.sum())
        r[f'rate_per_1000_below_{int(thr)}'] = float(1000 * m.mean())
        r[f'contribution_to_mean_below_{int(thr)}'] = float(g[m].sum() / g.size)
        if m.any():
            r[f'logpsi_median_below_{int(thr)}'] = float(np.median(lp[m]))
            r[f'g2_median_below_{int(thr)}'] = float(np.median(g2[m]))
            r[f'repeated_fraction_below_{int(thr)}'] = float(same[m].mean())
    # gap vs logpsi bins
    qs = np.percentile(lp, [0, 1, 5, 20, 50, 100])
    r['gap_by_logpsi_bin'] = []
    for a, b in zip(qs[:-1], qs[1:]):
        m = (lp >= a) & (lp <= b)
        r['gap_by_logpsi_bin'].append(dict(logpsi=[float(a), float(b)], n=int(m.sum()), mean_gap=float(g[m].mean()), median_gap=float(np.median(g[m]))))
    # block-jackknife SE of mean gap, and SE after trimming 0.5% tails (fixed thresholds from pooled percentiles)
    def bse(vals_blocks):
        n = len(vals_blocks); tot = sum(v.sum() for v in vals_blocks); cnt = sum(v.size for v in vals_blocks)
        jk = np.array([(tot - v.sum()) / (cnt - v.size) for v in vals_blocks])
        return float(tot / cnt), float(np.sqrt((n - 1) / n * ((jk - jk.mean())**2).sum()))
    gb = [g[:, 4*b:4*b+4] for b in range(len(fs))]
    r['mean_block_jack'] = bse(gb)
    for p in (0.5, 1.0):
        lo, hi = np.percentile(g, [p, 100 - p])
        gt = [np.clip(v, lo, hi) for v in gb]
        r[f'winsor_{p}_block_jack'] = bse(gt)
        gt = [v[(v >= lo) & (v <= hi)] for v in gb]
        r[f'trim_{p}_block_jack'] = bse(gt)
    # median with block jackknife
    r['median'] = float(np.median(g))
    res[tag] = r
print(json.dumps(res, indent=1))
json.dump(res, open('kgap_sampler.json', 'w'), indent=1)
