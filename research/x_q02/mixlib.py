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
