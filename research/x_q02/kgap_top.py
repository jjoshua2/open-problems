import numpy as np, glob, json
L = 30. * (14 * 4 * np.pi / 3) ** (1 / 3.)
def minnn(cfg):
    d = cfg[:, None, :] - cfg[None, :, :]; d -= L * np.round(d / L)
    dd = np.sqrt((d**2).sum(-1)); dd[np.arange(14), np.arange(14)] = np.inf
    i, j = np.unravel_index(dd.argmin(), dd.shape)
    return float(dd.min()), bool((i < 7) == (j < 7))
out = {}
for tag in ('star', 'pr52'):
    fs = sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    rows = []
    for bi, f in enumerate(fs):
        z = np.load(f); g = z['eloc'] - z['kgrad']
        for c in range(g.shape[0]):
            for s in range(g.shape[1]):
                nn, like = minnn(z['x'][c, s].reshape(14, 3))
                rows.append((float(g[c, s]), bi, c, s, float(z['logpsi'][c, s]), nn, like, float(z['eloc'][c, s])))
    rows.sort(key=lambda r: r[0])
    out[tag] = [dict(gap=r[0], block=r[1], chain=r[2], slot=r[3], logpsi=r[4], min_nn=r[5], like_spin_pair=r[6], eloc=r[7]) for r in rows[:15]]
    nn_all = np.array([r[5] for r in rows]); gp = np.array([r[0] for r in rows])
    # relation of gap to min nn
    bins = [0, 8, 10, 12, 15, 20, 100]
    out[tag + '_by_minnn'] = []
    for a, b in zip(bins[:-1], bins[1:]):
        m = (nn_all >= a) & (nn_all < b)
        out[tag + '_by_minnn'].append(dict(bin=[a, b], n=int(m.sum()), mean_gap=float(gp[m].mean()) if m.any() else None, median_gap=float(np.median(gp[m])) if m.any() else None, sum_gap=float(gp[m].sum())))
    out[tag + '_nn_percentiles'] = [float(v) for v in np.percentile(nn_all, [0, 0.1, 1, 5, 50])]
    # top negatives: how many like-spin
    out[tag + '_top100_like'] = int(sum(r[6] for r in rows[:100]))
    out[tag + '_all_like_frac'] = float(np.mean([r[6] for r in rows]))
for tag in ('star', 'pr52'):
    print(tag)
    for r in out[tag][:15]: print('  ', {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    for r in out[tag + '_by_minnn']: print('  ', {k: (round(v, 1) if isinstance(v, float) else v) for k, v in r.items()})
    print('   nn pct', out[tag + '_nn_percentiles'], 'top100 like', out[tag + '_top100_like'], 'all like frac', out[tag + '_all_like_frac'])
json.dump(out, open('kgap_top.json', 'w'), indent=1)
