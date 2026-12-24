import numpy as np, glob, os
def bank(b):
    fs = sorted(glob.glob(f'blocks_{b}/block_*.npz'))
    z = {k: np.concatenate([np.load(f)[k] for f in fs], 1) for k in ('logpsi', 'eloc', 'kgrad')}
    for k in ('eloc_other', 'kgrad_other', 'logpsi_other'):
        z[k] = np.concatenate([np.load('cross_local/' + b + '_' + os.path.basename(f))[k] for f in fs], 1)
    return z
for b in ('star','pr52'):
    z=bank(b)
    gs=(z['eloc']-z['kgrad']).ravel(); go=(z['eloc_other']-z['kgrad_other']).ravel()
    print(b,'corr gaps',np.corrcoef(gs,go)[0,1], flush=True)
    o=np.argsort(gs)[:6]
    print(' worst sampled-state gaps', np.round(gs[o]), ' other state gap there', np.round(go[o]))
    o=np.argsort(go)[:6]
    print(' worst other-state gaps', np.round(go[o]), ' sampled gap there', np.round(gs[o]))
    a=set(np.argsort(gs)[:50]); c=set(np.argsort(go)[:50]); print(' overlap top50', len(a&c))
    lr=(z['logpsi_other']-z['logpsi']).ravel()
    print(' log ratio pct', np.round(np.percentile(lr,[0,0.1,1,50,99,99.9,100]),2))
