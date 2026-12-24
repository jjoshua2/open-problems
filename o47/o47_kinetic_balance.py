#!/usr/bin/env python3
"""Summarize O-47 kinetic balance: per arm, reweighted <T_lap> - <T_grad> (uHa/e) with chain jackknife SE.
usage: python o47_kinetic_balance.py file.npz [file2.npz ...]"""
import numpy as np, sys, json
KEYS = ['base', 'shape', 'shape_dual', 'eb', 'eb_dual', 'shape_solo']
C26 = 1e6 / 26
def balance(Z, idx_chain=None):
    out = {}
    ls = Z['shape_log']
    for k in KEYS:
        lw = 2 * (Z[f'{k}_log'] - ls)
        w = np.exp(lw - lw.max()); w /= w.sum()
        tl = (w * Z[f'{k}_tl']).sum(); tg = (w * Z[f'{k}_tg']).sum()
        out[k] = (C26 * (tl - tg), C26 * tl, C26 * tg, float((w ** 2).sum() ** -1 / len(w)))
    return out
res = {}
for f in sys.argv[1:]:
    z = np.load(f)
    Z = {k: z[k] for k in z.files if z[k].ndim == 2}
    n, C = Z['rec'].shape
    full = balance(Z)
    jk = {k: [] for k in KEYS}
    for c in range(C):
        Zc = {k: np.delete(v, c, 1) for k, v in Z.items()}
        b = balance(Zc)
        for k in KEYS: jk[k].append(b[k][0])
    # block jackknife
    blk = Z['rec'][:, 0]
    ub = np.unique(blk)
    bj = {k: [] for k in KEYS}
    for b_ in ub:
        m = blk != b_
        Zb = {k: v[m] for k, v in Z.items()}
        b = balance(Zb)
        for k in KEYS: bj[k].append(b[k][0])
    r = dict(n_configs=int(n * C), blocks=([int(v) for v in z['done_list']] if 'done_list' in z.files else int(z['done_blocks'])), arms={})
    print(f'== {f}: {n*C} configs, {len(ub)} blocks ({ub.min()}..{ub.max()})')
    for k in KEYS:
        v = np.array(jk[k]); se_c = np.sqrt((C - 1) / C * ((v - v.mean()) ** 2).sum())
        v = np.array(bj[k]); nb = len(ub); se_b = np.sqrt((nb - 1) / nb * ((v - v.mean()) ** 2).sum())
        d, tl, tg, ess = full[k]
        se = max(se_c, se_b)
        r['arms'][k] = dict(diff=d, se=se, se_chain=se_c, se_block=se_b, T_lap=tl, T_grad=tg, reweight_ess_frac=ess)
        print(f'  {k:11s} T_lap-T_grad {d:+9.3f} +- {se:6.3f} uHa/e (chain {se_c:.3f}, block {se_b:.3f})  <T_lap> {tl:12.3f}  <T_grad> {tg:12.3f}  ESS/N {ess:.3f}')
    res[f] = r
json.dump(res, open(sys.argv[1].replace('.npz', '') + '_balance.json', 'w'), indent=1)
