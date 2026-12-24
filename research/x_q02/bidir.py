"""Bidirectional paired reweighting of star14_30 vs PR 52 on the directly sampled banks.
Bank A (samples from |psi_A|^2): weight to B is w = |psi_B/psi_A|^2.
  E_A = mean eloc_A ;  E_B = sum w eloc_B / sum w.
  gain of star over PR52 = E_PR52 - E_star.
Chain jackknife SE. Also reports the unpaired direct difference and a paired same-distribution local-energy difference."""
import numpy as np, glob, os, json, sys
def blocks(b):
    fs = sorted(glob.glob(f'blocks_{b}/block_*.npz'))
    return [f for f in fs if os.path.exists('cross_local/' + b + '_' + os.path.basename(f))]
def bank(b, b0=0):
    fs = blocks(b)[b0:]
    cat = lambda key, d: np.concatenate([np.load(f)[key] for f in fs], 1) if d is None else np.concatenate([np.load(d + '/' + b + '_' + os.path.basename(f))[key].reshape(np.load(f)['logpsi'].shape) for f in fs], 1)
    z = {k: cat(k, None) for k in ('logpsi', 'eloc', 'kgrad')}
    for k in ('eloc_other', 'kgrad_other', 'logpsi_other'):
        z[k] = cat(k, 'cross_local')
    return z, len(fs)
def est(z, b):
    # returns gain of star over pr52 estimated on bank b, using all samples
    lp, lo = z['logpsi'], z['logpsi_other']
    if b == 'star':   # A = star, B = pr52
        w = np.exp(2 * (lo - lp)); w /= w.mean()
        E_star = z['eloc'].mean(); E_pr = (w * z['eloc_other']).sum() / w.sum()
    else:             # A = pr52, B = star
        w = np.exp(2 * (lo - lp)); w /= w.mean()
        E_pr = z['eloc'].mean(); E_star = (w * z['eloc_other']).sum() / w.sum()
    return E_pr - E_star, w
def subset(z, idx):
    return {k: v[idx] for k, v in z.items()}
def jack(z, b):
    C = z['logpsi'].shape[0]
    full = est(z, b)[0]
    jk = np.array([est(subset(z, [c for c in range(C) if c != i]), b)[0] for i in range(C)])
    se = np.sqrt((C - 1) / C * ((jk - jk.mean())**2).sum())
    return full, se
def diag(z, b):
    g, w = est(z, b)
    ess = w.sum()**2 / (w**2).sum() / w.size
    # kinetic balance of the other state reweighted to its own distribution, and own
    kg_own = (z['eloc'] - z['kgrad']).mean()
    kg_oth = (w * (z['eloc_other'] - z['kgrad_other'])).sum() / w.sum()
    return dict(ess_fraction=float(ess), max_weight_over_mean=float(w.max() / w.mean()),
                kinetic_gap_sampled_state=float(kg_own), kinetic_gap_other_state_reweighted=float(kg_oth))
res = {}
drop = int(sys.argv[1]) if len(sys.argv) > 1 else 0
gains = []
for b in ('star', 'pr52'):
    if not blocks(b)[drop:]: continue
    z, n = bank(b, drop)
    if n == 0: continue
    g, se = jack(z, b)
    C = z['logpsi'].shape[0]
    per_chain = []
    r = dict(blocks_used=n, samples=int(z['eloc'].size), gain_star_over_pr52=float(g), jack_se=float(se))
    r.update(diag(z, b))
    # direct means on these blocks
    r['E_sampled_state'] = float(z['eloc'].mean())
    for nm, idx in (('uniform', range(0, C, 2)), ('compressed', range(1, C, 2))):
        zz = subset(z, list(idx))
        gg, ss = jack(zz, b)
        r['gain_' + nm] = [float(gg), float(ss)]
    # paired same-distribution local energy difference (not a variational difference; diagnostic)
    if b == 'star':
        dd = z['eloc_other'] - z['eloc']   # E_pr52 - E_star on star samples
    else:
        dd = z['eloc'] - z['eloc_other']
    m = dd.mean(1)
    r['paired_local_diff_same_distribution'] = [float(dd.mean()), float(m.std(ddof=1) / np.sqrt(C))]
    res[b] = r
    gains.append((g, se))
if len(gains) == 2:
    (g1, s1), (g2, s2) = gains
    # inverse-variance combination (banks independent)
    wts = np.array([1 / s1**2, 1 / s2**2])
    res['combined'] = dict(gain=float((g1 * wts[0] + g2 * wts[1]) / wts.sum()), se=float(np.sqrt(1 / wts.sum())),
                           direction_difference=[float(g1 - g2), float(np.hypot(s1, s2))])
print(json.dumps(res, indent=1))
