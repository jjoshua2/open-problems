import numpy as np, glob, os
def loadbank(b):
    fs = sorted(glob.glob(f'blocks_{b}/block_*.npz'))
    fs = [f for f in fs if os.path.exists('cross/' + b + '_' + os.path.basename(f))]
    lp = np.concatenate([np.load(f)['logpsi'] for f in fs], 1)
    lo = np.concatenate([np.load('cross/' + b + '_' + os.path.basename(f))['logpsi_other'].reshape(lp.shape[0], -1) for f in fs], 1)
    return lp, lo, len(fs)
for b in ('star', 'pr52'):
    lp, lo, n = loadbank(b)
    d = lo - lp
    w = np.exp(2 * (d - d.max()))
    ess = w.sum()**2 / (w**2).sum() / w.size
    print(b, 'blocks with cross', n, 'std dlog', round(float(d.std()), 3), 'ESS frac other', round(float(ess), 4), 'max w/mean', round(float(w.max()/w.mean()), 1),
          'quantiles dlog', np.percentile(d, [0.1, 1, 50, 99, 99.9]).round(2))
    print('  chain weight shares', np.round(w.sum(1)/w.sum(), 3))
