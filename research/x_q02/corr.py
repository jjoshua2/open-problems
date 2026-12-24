import numpy as np, glob, os
for b in ('pr52','star'):
    fs = [f for f in sorted(glob.glob(f'blocks_{b}/block_*.npz')) if os.path.exists('cross_local/' + b + '_' + os.path.basename(f))]
    if not fs: continue
    def L(key, other=False):
        return np.concatenate([np.load(('cross_local/' + b + '_' + os.path.basename(f)) if other else f)[key].reshape(-1) for f in fs])
    e = L('eloc'); eo = L('eloc_other', True); lp = L('logpsi'); lo = L('logpsi_other', True); k = L('kgrad'); ko = L('kgrad_other', True)
    d = eo - e
    o = np.argsort(-np.abs(d))[:8]
    print(b, len(fs))
    for i in o:
        print('  d %9.1f  e %9.1f eo %9.1f  k %9.1f ko %9.1f  logpsi %.2f other %.2f' % (d[i], e[i], eo[i], k[i], ko[i], lp[i], lo[i]))
    a = np.abs(d)
    print('  frac |d|>500', (a>500).mean().round(4), ' >1000', (a>1000).mean().round(4), ' contribution of |d|>500 to mean', (d[a>500].sum()/len(d)).round(2))
    print('  logpsi quantiles', np.percentile(lp,[0,0.5,1,5,50]).round(2), 'other', np.percentile(lo,[0,0.5,1,5,50]).round(2))
