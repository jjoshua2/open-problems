"""Analyse vmctheta.py outputs: energy, <S^2>, kinetic/potential parts and crowding per run, with chain-blocked errors; paired differences vs base."""
import sys, os, json, numpy as np
d = sys.argv[1]; name = sys.argv[2]; tags = sys.argv[3].split(','); n = int(name.split('_')[1])
L = np.sqrt(np.pi * n) * float(name.split('_')[-1])
def load(tag):
    p = f'{d}/{name}_{tag}.npz'
    if os.path.exists(p): z = np.load(p); return z, len(z['E']), 'final'
    z = np.load(f'{d}/{name}_{tag}.ckpt.npz'); return z, int(z['kept']), f'ckpt kept={int(z["kept"])}'
def blk(v):
    cm = np.nanmean(v, 0); return float(np.nanmean(v)), float(np.std(cm, ddof=1) / np.sqrt(len(cm)))
def compress_frac(X, thr=0.03):
    # X (T,B,n,2) rs units -> fraction of records whose sampled points lie in < thr of the cell area (compression proxy)
    out = []
    for rec in X:
        for x in rec:
            g = np.floor((x % 1.0) * 8).astype(int); cells = len(set(map(tuple, g)))
            out.append(cells)
    return float(np.mean(out))
res = {}; base_r = None
for tag in tags:
    z, k, st = load(tag)
    E, S2, C = z['E'][:k], z['S2'][:k], z['crowd'][:k]
    e, ee = blk(E); s, se = blk(S2)
    r = dict(status=st, nrec=int(k), E_uhae=e / n * 1e6, E_err=ee / n * 1e6, S2=s, S2_err=se, S2_median=float(np.nanmedian(S2)),
             minnn=float(C[..., 0].mean()), mednn=float(C[..., 1].mean()), maxcnt=float(C[..., 2].mean()),
             p_cnt_ge5=float((C[..., 2] >= 5).mean()),
             half1_E=float(np.nanmean(E[:k // 2]) / n * 1e6), half2_E=float(np.nanmean(E[k // 2:]) / n * 1e6),
             half1_S2=float(np.nanmean(S2[:k // 2])), half2_S2=float(np.nanmean(S2[k // 2:])))
    if 'K' in z.files and len(z['K']):
        K = z['K'][:k]; V = z['V'][:k]
        r['K_uhae'], r['K_err'] = [v / n * 1e6 for v in blk(K)]; r['V_uhae'], r['V_err'] = [v / n * 1e6 for v in blk(V)]
        r['minus_V_over_K'] = float(-np.nanmean(V) / np.nanmean(K))
    if base_r is None: base_r = r
    else:
        r['dE_uhae'] = r['E_uhae'] - base_r['E_uhae']; r['dE_err'] = float(np.hypot(r['E_err'], base_r['E_err']))
        r['dS2'] = r['S2'] - base_r['S2']; r['dS2_err'] = float(np.hypot(r['S2_err'], base_r['S2_err']))
        if 'K_uhae' in r and 'K_uhae' in base_r:
            r['dK_uhae'] = r['K_uhae'] - base_r['K_uhae']; r['dK_err'] = float(np.hypot(r['K_err'], base_r['K_err']))
            r['dV_uhae'] = r['V_uhae'] - base_r['V_uhae']; r['dV_err'] = float(np.hypot(r['V_err'], base_r['V_err']))
    res[tag] = r
    print(name, tag, json.dumps({kk: (round(v, 3) if isinstance(v, float) else v) for kk, v in r.items()}), flush=True)
json.dump(res, open(f'{d}/vmcanal_{name}.json', 'w'), indent=1)
