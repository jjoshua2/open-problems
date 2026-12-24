# SPDX-License-Identifier: Apache-2.0
"""O-09 analysis: four-corner motion/amplitude contrasts vs each structural feature."""
import sys
from o09common import *

ck = HERE / 'ckpt'
SECOND = lambda x: x[len(x) // 2:]   # size.py convention: second half of chains
ALL = lambda x: x

_feat_cache = {}
def delta_logpsi(feature, rs, v):
    """Change of the starting log|psi| relative to the sampled midpoint state (strength 1/2, original p)."""
    if feature == 'strength':
        return None
    if rs not in _feat_cache:
        y, x = positions(rs)
        _feat_cache[rs] = tuple(f.reshape(*y.shape[:2], 8) for f in shell_features(x))
    Fc, Fs = _feat_cache[rs]
    p0 = rescale(rs)[2]
    if feature == 'charge': return (v - p0[0]) * Fc[:, :, 0]
    if feature == 'spin': return (v - p0[8]) * Fs[:, :, 0]
    if feature == 'allcharge': return (v - 1.) * np.einsum('ijk,k->ij', Fc, p0[:8])
    if feature == 'allspin': return (v - 1.) * np.einsum('ijk,k->ij', Fs, p0[8:16])
    raise ValueError(feature)

def load(feature, rs):
    d = np.load(ck / f'{feature}_{rs}.npz')
    vals = sorted({k.split('/')[0] for k in d.files}, key=float)
    out = []
    for k in vals:
        half = tuple(d[f'{k}/half/{i}'] for i in range(5))
        full = tuple(d[f'{k}/full/{i}'] for i in range(5))
        base = d[k + '/base']
        dl = delta_logpsi(feature, rs, float(k))
        if dl is not None:
            # every arm is Psi_start(x) * exp(b A(x)) / |map|, so the starting log amplitude enters every arm weight
            half = (half[0] + 2 * dl,) + tuple(half[1:])
            full = (full[0] + 2 * dl,) + tuple(full[1:])
            base = base + np.stack([2 * dl, 0 * dl], axis=-1)
        out.append((float(k), half, full, base))
    return out

def chain_jack(fn, nchain):
    p = fn(np.ones(nchain, bool))
    jk = np.array([fn(np.arange(nchain) != j) for j in range(nchain)])
    return p, (nchain - 1) * jk.std(axis=0, ddof=1) / np.sqrt(nchain), jk

def arm_energy(y):
    return stats(y)[0]

def base_energy(base):
    return stats(base)[0]

keys = ['map', 'amplitude', 'both', 'interaction']

def summarize(feature, rs, part=SECOND):
    rows = []
    data = load(feature, rs)
    nchain = data[0][3].shape[0]
    for v, half, full, base in data:
        cs = corners(half, full, part)
        c = contrasts(list(map(stats, cs)))
        b = stats(part(base))
        # optimal outer coefficients: constrained response solve on first half of chains, full duration (analyze.py convention)
        cut = len(base) // 2
        coef = solve(tuple(q[:cut] for q in full))
        # chain jackknife of contrasts, base, coefficients
        idx_part = np.where(np.isin(np.arange(nchain), part(np.arange(nchain))))[0]
        m = len(idx_part)
        def fn(sub):
            sel = np.zeros(nchain, bool); sel[idx_part[sub]] = True
            cc = corners(half, full, lambda q: q[sel])
            r = contrasts(list(map(stats, cc)))
            return np.array([r[k][0] for k in keys] + [stats(base[sel])[0]])
        def chain_jack_part(fn):
            p = fn(np.arange(m))
            jack = np.array([fn(np.arange(m) != j) for j in range(m)])
            return p, (m - 1) * jack.std(axis=0, ddof=1) / np.sqrt(m), jack
        allmask = np.ones(nchain, bool)
        p, err, jk = chain_jack_part(fn)
        # coefficients jackknife over all chains (train = first half of kept chains)
        def fnc(mask):
            ids = np.where(mask)[0]
            c2 = len(ids) // 2
            return solve(tuple(q[ids[:c2]] for q in full))
        pc, ec, _ = chain_jack(fnc, nchain)
        rows.append(dict(value=v, **{k: [c[k][0], c[k][1]] for k in keys},
                         jack_se=dict(zip(keys + ['base'], err)),
                         base=[b[0], blocks(b[1])], base_ess=b[3], base_peak_chain=b[5],
                         ess=c['ess'], peak_chain=c['peak_chain'], coefficients=coef.tolist(),
                         coefficients_jack_se=ec.tolist(), jack=jk))
    return rows
