# SPDX-License-Identifier: Apache-2.0
"""O-09: put the feature sweeps on one footing.
sigma_f = std over the sampled draws of the starting log|psi| change per unit feature (the sampled midpoint state).
Reliable side: the central pair (reference -/+ h) if both have base ESS >= 0.15, otherwise the one-sided slope
from the reference to the reliable neighbour on the stronger-correlation side is reported separately.
Also: paired change of each outer coefficient is not differentiated; coefficients are tabulated in the report."""
from o09report import *

def sigma(feature, rs):
    y, x = positions(rs)
    Fc, Fs = shell_features(x)
    p0 = rescale(rs)[2]
    if feature == 'strength':
        a = np.load(f'archive/n{rs}.npz')['a'][:, :, 1].reshape(-1)
        return a.std()
    if feature == 'charge': return Fc[:, 0].std()
    if feature == 'spin': return Fs[:, 0].std()
    if feature == 'allcharge': return (Fc @ p0[:8]).std()
    if feature == 'allspin': return (Fs @ p0[8:16]).std()

def one_sided(rows, i, j, q='interaction'):
    k = QS.index(q)
    dv = rows[j]['value'] - rows[i]['value']
    p = (rows[j][q][0] - rows[i][q][0]) / dv
    dj = (rows[j]['jack'][:, k] - rows[i]['jack'][:, k]) / dv
    n = len(dj)
    return p, (n - 1) * dj.std(ddof=1) / np.sqrt(n)

if __name__ == '__main__':
    res = {}
    for f in FEATS:
        for rs in (30, 40, 50):
            rows, iref = table(f, rs)
            sg = sigma(f, rs)
            lo, hi = iref - 1, iref + 1
            ess_lo, ess_hi = rows[lo]['base_ess'], rows[hi]['base_ess']
            cen = slope(rows, iref, 'interaction', lo, hi)
            # reliable neighbour: for charge/allcharge the stronger-correlation side is the more negative / larger value
            side_lo = one_sided(rows, iref, lo)
            side_hi = one_sided(rows, iref, hi)
            use = cen if min(ess_lo, ess_hi) >= .15 else (side_lo if ess_lo >= ess_hi else side_hi)
            kind = 'central' if min(ess_lo, ess_hi) >= .15 else ('toward lower value' if ess_lo >= ess_hi else 'toward higher value')
            # slopes of M, A, G, base using same stencil
            others = {}
            for q in ['map', 'amplitude', 'both', 'base']:
                if kind == 'central': others[q] = slope(rows, iref, q, lo, hi)
                elif kind == 'toward lower value': others[q] = one_sided(rows, iref, lo, q)
                else: others[q] = one_sided(rows, iref, hi, q)
            o = dict(sigma=sg, kind=kind, ess_pair=[ess_lo, ess_hi], dI=use, dI_central=cen, dI_lower=side_lo, dI_upper=side_hi,
                     dI_per_sigma=[use[0] / sg, use[1] / sg], **{'d' + q: v for q, v in others.items()},
                     **{'d' + q + '_per_sigma': [v[0] / sg, v[1] / sg] for q, v in others.items()})
            res[f'{f}_{rs}'] = o
            fm = lambda t: '%9.3f+-%7.3f' % tuple(t)
            print(f'{f:9s} {rs} sigma {sg:8.4f} {kind:20s} ess {ess_lo:.3f}/{ess_hi:.3f} | dI/dv {fm(use)} | dI/dsigma {fm(o["dI_per_sigma"])} | dM/dsig {fm(o["dmap_per_sigma"])} | dA/dsig {fm(o["damplitude_per_sigma"])} | dG/dsig {fm(o["dboth_per_sigma"])} | dE0/dsig {fm(o["dbase_per_sigma"])}')
    save(HERE / 'normalized.json', res)
