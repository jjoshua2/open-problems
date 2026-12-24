import numpy as np, glob
from mixlib import chain_stats
for tag in ('star', 'pr52'):
    fs = sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    e = np.concatenate([np.load(f)['eloc'] for f in fs], 1); k = np.concatenate([np.load(f)['kgrad'] for f in fs], 1)
    g = e - k; nb = len(fs)
    out = []
    for b0 in (0, 20, 40, 60):
        m, s = chain_stats(g[:, b0*4:])
        out.append((b0, round(m, 1), round(s, 1)))
    # robust: winsorize? report median of per-sample gap and trimmed mean
    fl = g.ravel()
    tm = fl[(fl > np.percentile(fl, 0.5)) & (fl < np.percentile(fl, 99.5))].mean()
    print(tag, nb, 'kinetic gap by drop:', out, 'median', round(float(np.median(fl)), 1), 'trimmed 0.5%', round(float(tm), 1), 'std', round(float(fl.std()), 0))
