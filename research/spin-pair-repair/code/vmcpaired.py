"""Paired and unpaired differences vs base for vmctheta.py outputs.
Both runs start from the same bank configurations with the same seed, so chain index b is matched across runs.
Paired: per-chain mean difference, error = std(chain diffs)/sqrt(B). Unpaired: difference of means with independent chain errors."""
import sys, os, json, numpy as np
d, name, tags = sys.argv[1], sys.argv[2], sys.argv[3].split(','); n = int(name.split('_')[1])
def load(tag):
    p = f'{d}/{name}_{tag}.npz'
    if os.path.exists(p): z = np.load(p); return z, len(z['E']), 'final'
    z = np.load(f'{d}/{name}_{tag}.ckpt.npz'); return z, int(z['kept']), f'ckpt kept={int(z["kept"])}'
def cm(v): return np.nanmean(v, 0)
out = {}
zb, kb, sb = load('base'); base = {q: cm(zb[q][:kb]) for q in ['E', 'S2', 'K', 'V'] if q in zb.files}
for tag in tags:
    z, k, st = load(tag); r = dict(status=st, nrec=k, nchains=int(z['E'].shape[1]))
    for q in ['E', 'S2', 'K', 'V']:
        if q not in z.files or q not in base: continue
        c = cm(z[q][:k]); b = base[q]; sc = 1e6 / n if q != 'S2' else 1.0
        r[q] = float(c.mean() * sc); r[q + '_err'] = float(c.std(ddof=1) / np.sqrt(len(c)) * sc)
        if tag != 'base':
            dfp = c - b
            r['d' + q + '_paired'] = float(dfp.mean() * sc); r['d' + q + '_paired_err'] = float(dfp.std(ddof=1) / np.sqrt(len(dfp)) * sc)
            r['d' + q + '_unpaired'] = float((c.mean() - b.mean()) * sc)
            r['d' + q + '_unpaired_err'] = float(np.hypot(c.std(ddof=1) / np.sqrt(len(c)), b.std(ddof=1) / np.sqrt(len(b))) * sc)
            r['chain_corr_' + q] = float(np.corrcoef(c, b)[0, 1])
    C = z['crowd'][:k]
    r['minnn'] = float(C[..., 0].mean()); r['mednn'] = float(C[..., 1].mean()); r['maxcnt'] = float(C[..., 2].mean()); r['p_cnt_ge5'] = float((C[..., 2] >= 5).mean())
    S2 = z['S2'][:k]; E = z['E'][:k]
    r['S2_median'] = float(np.nanmedian(S2)); r['half1_E'] = float(np.nanmean(E[:k // 2]) / n * 1e6); r['half2_E'] = float(np.nanmean(E[k // 2:]) / n * 1e6)
    r['half1_S2'] = float(np.nanmean(S2[:k // 2])); r['half2_S2'] = float(np.nanmean(S2[k // 2:]))
    r['S2_min_sample'] = float(np.nanmin(S2)); r['S2_max_sample'] = float(np.nanmax(S2)); r['n_nonfinite'] = int((~np.isfinite(E)).sum() + (~np.isfinite(S2)).sum())
    out[tag] = r
    print(name, tag, json.dumps({kk: (round(v, 3) if isinstance(v, float) else v) for kk, v in r.items()}), flush=True)
if len(sys.argv) > 4: json.dump(out, open(sys.argv[4], 'w'), indent=1)
