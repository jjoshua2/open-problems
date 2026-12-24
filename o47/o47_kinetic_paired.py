#!/usr/bin/env python3
"""Paired per-arm kinetic imbalance: for each arm, weighted mean of d_k = T_lap - T_grad reweighted to arm k,
and arm-minus-reference differences (paired on the same configs). Pools several files. Chain jackknife SE.
usage: python o47_kinetic_paired.py file.npz [file.npz ...]"""
import numpy as np, sys
KEYS = ['base', 'shape', 'shape_dual', 'eb', 'eb_dual', 'shape_solo']
C26 = 1e6 / 26
CON = [('shape_dual', 'shape'), ('eb_dual', 'eb'), ('shape_solo', 'shape'), ('shape', 'base'), ('eb', 'base')]
def load(files):
    parts = []
    for fi, f in enumerate(files):
        z = np.load(f)
        D = {k: z[k] for k in z.files if z[k].ndim == 2}
        D['grp'] = np.full(D['rec'].shape, fi)
        parts.append(D)
    return parts
def stats(parts):
    out = {}
    num = {}; den = {}
    for D in parts:
        ls = D['shape_log']
        for k in KEYS:
            w = np.exp(2 * (D[f'{k}_log'] - ls))
            d = D[f'{k}_tl'] - D[f'{k}_tg']
            num[k] = num.get(k, 0) + (w * d).sum(); den[k] = den.get(k, 0) + w.sum()
    for k in KEYS: out[k] = C26 * num[k] / den[k]
    for a, b in CON: out[f'{a}-{b}'] = out[a] - out[b]
    return out
def jack(parts):
    full = stats(parts)
    C = parts[0]['rec'].shape[1]
    vals = []
    for c in range(C):
        vals.append(stats([{k: np.delete(v, c, 1) for k, v in D.items()} for D in parts]))
    se = {k: np.sqrt((C - 1) / C * sum((v[k] - np.mean([u[k] for u in vals])) ** 2 for v in vals)) for k in full}
    return full, se
parts = load(sys.argv[1:])
n = sum(D['rec'].size for D in parts)
full, se = jack(parts)
print(f'files {sys.argv[1:]}  configs {n}')
for k in list(KEYS) + [f'{a}-{b}' for a, b in CON]:
    print(f'  {k:18s} <T_lap - T_grad>_arm {full[k]:+9.3f} +- {se[k]:7.3f} uHa/e')
