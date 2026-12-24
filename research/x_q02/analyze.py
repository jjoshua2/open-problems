import numpy as np, glob, sys, json
from scipy.stats import rankdata
from scipy.special import ndtri
def load(tag):
    fs = sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    d = {k: np.concatenate([np.load(f)[k] for f in fs], axis=1) for k in ('x','logpsi','eloc','kgrad')}
    acc = np.mean([np.load(f)['acc'] for f in fs], axis=0)
    d['acc'] = acc; d['nb'] = len(fs)
    return d
def rhat(a):
    # a: (chains, n) split R-hat
    C, n = a.shape; h = n // 2
    s = np.concatenate([a[:, :h], a[:, h:2*h]], 0)
    m = s.mean(1); W = s.var(1, ddof=1).mean(); B = h * m.var(ddof=1)
    return float(np.sqrt(((h-1)/h*W + B/h) / W))
def rank_rhat(a):
    r = rankdata(a).reshape(a.shape)
    z = ndtri((r - 0.375) / (r.size + 0.25))
    return max(rhat(z), rhat(np.abs(z - np.median(z))))
def chain_stats(a):
    m = a.mean(1)
    return float(a.mean()), float(m.std(ddof=1) / np.sqrt(len(m)))
out = {}
res = {}
for tag in ('star', 'pr52'):
    if not glob.glob(f'blocks_{tag}/block_*.npz'): continue
    d = load(tag); res[tag] = d
    e = d['eloc']; lp = d['logpsi']
    # clip? report raw
    E, se = chain_stats(e)
    kg, kgse = chain_stats(e - d['kgrad'])
    u = chain_stats(e[0::2]); c = chain_stats(e[1::2])
    nn = []
    X = d['x'].reshape(*d['x'].shape[:2], 14, 3)
    Lb = 30 * (14*4*np.pi/3)**(1/3.)
    dif = X[:, :, :, None, :] - X[:, :, None, :, :]
    dif -= Lb * np.round(dif / Lb)
    dist = np.sqrt((dif**2).sum(-1)) + np.eye(14)[None, None] * 1e9
    mind = dist.min(-1).min(-1)
    out[tag] = dict(blocks=d['nb'], samples=int(e.size), E=E, se=se, median=float(np.median(e)),
        rhat_E=rhat(e), rank_rhat_E=rank_rhat(e), rhat_log=rhat(lp), rank_rhat_log=rank_rhat(lp),
        kinetic_gap=kg, kinetic_gap_se=kgse, uniform=(u[0], u[1]), compressed=(c[0], c[1]),
        start_diff=u[0]-c[0], start_diff_se=float(np.hypot(u[1], c[1])),
        acc_mean=float(d['acc'].mean()), min_nn_bohr=float(mind.min()), median_min_nn_bohr=float(np.median(mind)),
        eloc_std=float(e.std()), max_abs_eloc=float(np.abs(e).max()))
if 'star' in res and 'pr52' in res:
    a, b = out['star'], out['pr52']
    out['diff_star_minus_pr52'] = (a['E'] - b['E'], float(np.hypot(a['se'], b['se'])))
    out['gain_pr52_minus_star'] = (b['E'] - a['E'], float(np.hypot(a['se'], b['se'])))
print(json.dumps(out, indent=1))
