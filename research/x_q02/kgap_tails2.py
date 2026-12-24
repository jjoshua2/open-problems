"""Tail structure of eloc, kgrad and gap=eloc-kgrad; block-bootstrap SE; tail counts star vs PR52; low-logpsi occupancy."""
import numpy as np, glob, json
res = {}
rng = np.random.default_rng(0)
def blocks_of(tag, key):
    fs = sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    return [np.load(f)[key] for f in fs]
for tag in ('star', 'pr52'):
    E = blocks_of(tag, 'eloc'); K = blocks_of(tag, 'kgrad'); LP = blocks_of(tag, 'logpsi')
    e = np.concatenate(E, 1); k = np.concatenate(K, 1); lp = np.concatenate(LP, 1); g = e - k
    nb = len(E)
    r = {}
    for nm, a in (('eloc', e), ('kgrad', k), ('gap', g)):
        fl = a.ravel()
        r[nm] = dict(mean=float(fl.mean()), median=float(np.median(fl)), std=float(fl.std()), min=float(fl.min()), max=float(fl.max()),
                     pct=[float(v) for v in np.percentile(fl, [0.1, 1, 99, 99.9])])
    # block bootstrap of means
    def boot(arrs, B=4000):
        bm = np.array([a.mean() for a in arrs]); 
        idx = rng.integers(0, nb, (B, nb)); return float(bm[idx].mean(1).std())
    r['boot_se'] = dict(eloc=boot(E), kgrad=boot(K), gap=boot([E[i] - K[i] for i in range(nb)]))
    # tail counts
    for thr in (0, 5e4, 1e5, 2e5):
        r[f'kgrad_above_{int(thr)}_per_1000'] = float(1000 * (k > thr).mean())
    for thr in (-5e4, -1e5):
        r[f'eloc_below_{int(thr)}_per_1000'] = float(1000 * (e > 0).mean()) if False else float(1000 * (e < thr).mean())
    # contribution of top kgrad samples to mean kgrad
    ks = np.sort(k.ravel())[::-1]
    r['kgrad_mean_without_top10'] = float(ks[10:].mean()); r['kgrad_mean'] = float(ks.mean())
    es = np.sort(e.ravel())
    r['eloc_mean_without_bottom10'] = float(es[10:].mean())
    # low logpsi occupancy
    for q in (3, 4, 5, 6):
        r[f'frac_logpsi_below_{q}'] = float((lp < q).mean())
    # correlation of gap with logpsi
    r['spearman_gap_logpsi'] = float(np.corrcoef(np.argsort(np.argsort(g.ravel())), np.argsort(np.argsort(lp.ravel())))[0, 1])
    # per-block gap series: largest negative blocks
    bg = np.array([(E[i] - K[i]).mean() for i in range(nb)])
    o = np.argsort(bg)[:8]
    r['worst_blocks'] = [[int(i), round(float(bg[i]), 0)] for i in o]
    r['block_gap_median'] = float(np.median(bg))
    # gap by run segment (quarters)
    r['gap_by_quarter'] = [float(g[:, 4 * a:4 * b].mean()) for a, b in zip(np.linspace(0, nb, 5)[:-1].astype(int), np.linspace(0, nb, 5)[1:].astype(int))]
    # chain means of kgrad and eloc
    res[tag] = r
print(json.dumps(res, indent=1))
json.dump(res, open('kgap_tails2.json', 'w'), indent=1)
