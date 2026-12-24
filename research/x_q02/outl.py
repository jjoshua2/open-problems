import numpy as np, glob, os, sys
sys.path.insert(0, '.')
from engine import State
fs = [f for f in sorted(glob.glob('blocks_pr52/block_*.npz')) if os.path.exists('cross_local/pr52_' + os.path.basename(f))]
X = np.concatenate([np.load(f)['x'].reshape(-1, 42) for f in fs]); e = np.concatenate([np.load(f)['eloc'].reshape(-1) for f in fs])
eo = np.concatenate([np.load('cross_local/pr52_' + os.path.basename(f))['eloc_other'].reshape(-1) for f in fs])
idx = np.argsort(-np.abs(eo - e))[:3]
norm = np.random.default_rng(0).choice(len(X), 3, replace=False)
S = {t: State(t) for t in ('star', 'pr52')}
sel = np.concatenate([idx, norm])
for h in (3e-4, 1e-4, 3e-5, 1e-5):
    a = S['star'].local(X[sel], h=h)['eloc']; b = S['pr52'].local(X[sel], h=h)['eloc']
    print('h', h, 'star', np.round(a, 1), 'pr52', np.round(b, 1))
print('stored', np.round(eo[sel], 1), np.round(e[sel], 1))
# distances to nodes? print min pair distance
Lb = 30 * (14*4*np.pi/3)**(1/3.)
for i in sel:
    P = X[i].reshape(14, 3); dif = P[:, None] - P[None]; dif -= Lb*np.round(dif/Lb)
    dd = np.sqrt((dif**2).sum(-1)) + np.eye(14)*1e9
    print(i, 'min dist same spin', dd[:7, :7].min().round(2), dd[7:, 7:].min().round(2), 'opp', dd[:7, 7:].min().round(2))
