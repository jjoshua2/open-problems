#!/usr/bin/env python3
"""O-47 analysis: paired arm savings from direct |psi_shape|^2 samples, by proposal family and start group.
Savings are reference minus candidate in uHa/e (positive = candidate lower)."""
import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
SD = os.path.join(HERE, 'research/heg2d-rs50/neural/HEG2D-size')
BB = os.path.join(HERE, 'research/heg2d-rs50/neural/')
os.chdir(SD)
sys.path[1:1] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
from equations import stats

def wmean(lw, E):
    w = np.exp(lw - lw.max()); w /= w.sum()
    return float((w * E).sum()), w

def ess(w):
    return float(1.0 / (len(w) * (w ** 2).sum()))

def arm_energy(lw, E):
    return wmean(lw, E)[0]

CONTRASTS = [('shape', 'base'), ('shape_dual', 'base'), ('shape_dual', 'shape'), ('eb', 'base'), ('eb_dual', 'base'),
             ('eb_dual', 'eb'), ('eb', 'shape'), ('shape_solo', 'shape')]

def saving(D, a, b, idx=None):
    """E_b - E_a over selected samples. D[k] = (lw, E) arrays flat."""
    la, Ea = D[a]; lb, Eb = D[b]
    if idx is not None:
        la, Ea, lb, Eb = la[idx], Ea[idx], lb[idx], Eb[idx]
    return arm_energy(lb, Eb) - arm_energy(la, Ea)

def load_run(d, stride_tag='s1'):
    z = np.load(os.path.join(d, f'scores_{stride_tag}.npz'))
    S = {k: z[k] for k in z.files}
    blocks = sorted(glob.glob(os.path.join(d, 'block_*.npz')))
    dg = {}
    Z = [np.load(b) for b in blocks[:int(z['done_blocks'])]]
    for k in ['logabs', 'rg', 'mind', 'm2', 'nb015', 'nb025', 'cluster']:
        dg[k] = np.concatenate([q[k] for q in Z])  # (records, chains)
    acc = [float(q['acc']) for q in Z]
    return S, dg, acc, len(Z)

def chain_bootstrap(D, a, b, nboot=400, seed=0, idx=None):
    """delete-chain jackknife-like bootstrap over chains. D arrays shaped (n, chains) flattened? we pass 2D."""
    pass

def rhat(X):
    # X: (chains, n)
    m, n = X.shape
    if n < 4 or m < 2: return np.nan
    cm = X.mean(1); W = X.var(1, ddof=1).mean(); B = n * cm.var(ddof=1)
    v = (n - 1) / n * W + B / n
    return float(np.sqrt(v / W)) if W > 0 else np.nan

def split_rhat(Xs):
    segs = []
    for X in Xs:
        R = X.shape[0]; h = R // 2
        segs.append(X[:h].T); segs.append(X[R - h:].T)
    return rhat(np.concatenate(segs, 0))
