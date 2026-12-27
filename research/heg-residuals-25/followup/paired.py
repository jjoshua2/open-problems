"""Paired normalized differences for multiple smooth tilts on the SAME parent chains.

All inputs to compare() use per-electron microhartrees for energies, and log amplitudes
for the tilts. Keep the two ratio influences correlated, even for non-parent contrasts.
"""
import numpy as np
from scipy.stats import chi2
from qrec_verify import stats


def describe(z):
    return dict(**stats.rhat(z), **stats.ess(z))


def ratio(w, y):
    # Stable centering matters when changes are tiny compared with the base energy.
    m = (w*y).sum()/w.sum()
    num, den = (w*y).sum(1), w.sum(1)
    loo = (num.sum()-num)/(den.sum()-den)
    halves = [(w[:, h]*y[:, h]).sum()/w[:, h].sum() for h in np.array_split(np.arange(y.shape[1]), 2)]
    return m, (w/w.mean())*(y-m), loo, np.array(halves)


def compare(e, variations, pairs, *, max_shift=1):
    """e[chain,draw]. Each variation is (log tilt, gradient cost, local shift)."""
    if e.ndim != 2 or min(e.shape)<2 or not np.isfinite(e).all():
        raise ValueError("invalid energy")
    out = {}
    e = e-e.mean()
    for name, (u,cost,local) in variations.items():
        for arr in (u,cost,local):
            if arr.shape != e.shape or not np.isfinite(arr).all():
                raise ValueError("shape or nonfinite value")
        if np.max(abs(u))>max_shift or cost.min() < 0:
            raise ValueError("outside bounded tilt")
        w = np.exp(2*u)
        out[name] = dict(overlap=w.mean()**2/(w*w).mean(), max_weight=w.max()/w.mean(),
                         cost=(cost*w).sum()/w.sum(), log_tilt=describe(u))
    shifts = {label:{} for label in pairs}
    for method, k in [('gradient_cost',1), ('local',2)]:
        rows = {'parent':ratio(np.ones_like(e), e)}
        for name, var in variations.items():
            rows[name] = ratio(np.exp(2*var[0]), e + var[k])
        for label,(a,b) in pairs.items():
            delta, influence, loo, halves = (x-y for x,y in zip(rows[a],rows[b]))
            chain = influence.mean(1)
            info = dict(delta=delta,se=chain.std(ddof=1)/np.sqrt(len(chain)),
                        loo=[loo.min(),loo.max()], halves=halves.tolist(),
                        largest_draw=abs(influence).max()/influence.size,
                        influence=describe(influence))
            shifts[label][method] = info
    return dict(variations=out, shifts=shifts)


def pool(runs, *, by_draws=False):
    """Independent groups, with the seed-level dispersion shown separately."""
    if len(runs)<2 or len({r['seed'] for r in runs})!=len(runs):
        raise ValueError('need distinct seeds')
    n = len(runs)
    sizes = np.array([r['draws']*r['chains'] for r in runs])
    if not by_draws and np.ptp(sizes)>0:
        raise ValueError('primary pool expects same sample counts')
    weights = sizes/sizes.sum()
    out = {}
    for name, row in runs[0]['shifts'].items():
        out[name] = {}
        for method in row:
            obs = [r['shifts'][name][method] for r in runs]
            mu, se = np.array([[a['delta'],a['se']] for a in obs]).T
            if not np.all(se>0):
                raise ValueError('zero or invalid SE')
            q = np.sum(((mu-np.average(mu, weights=1/se**2))/se)**2)
            out[name][method] = dict(delta=mu@weights,se=np.linalg.norm(weights*se),
                                     seed_se=mu.std(ddof=1)/np.sqrt(n) if not by_draws else None,
                                     q=q,df=n-1,p=chi2.sf(q,n-1))
    return out
