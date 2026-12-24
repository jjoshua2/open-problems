"""Crowding check for a reweighted correction: compare nearest-neighbour and local-density statistics under |psi_0|^2 and under the reweighted |psi_theta|^2."""
import sys, json, numpy as np, rwanal as A
name, path, js = sys.argv[1:4]; keys = sys.argv[4].split(',')
R = A.load(path, name); d = json.load(open(js)); n = R['n']; rs = R['rs']
L = np.sqrt(np.pi * n) * rs
X = R["x"].reshape(-1, n, 2) / L
def stats(xr):
    dd = xr[:, None] - xr[None]; dd -= np.round(dd); dist = np.sqrt((dd ** 2).sum(-1)) * L
    np.fill_diagonal(dist, np.inf)
    nn = dist.min(1)
    cnt = (dist < 1.5 * rs).sum(1) + 1
    # opposition: same spin nn
    return nn.min() / rs, np.median(nn) / rs, cnt.max()
S = np.array([stats(x) for x in X])
for key in ['base'] + keys:
    if key == 'base': w = np.ones(len(S))
    else:
        th = np.array(d[key]['theta']) * float(sys.argv[5] if len(sys.argv) > 5 else 1.0)
        dF = R['F'] @ th; w = np.exp(2 * (dF - dF.max()))
    w = w / w.sum()
    ess = 1 / np.sum(w ** 2) / len(w)
    print(name, key, 'ESS %.2f' % ess, 'mean min-nn/rs %.3f' % (w @ S[:, 0]), 'mean median-nn/rs %.3f' % (w @ S[:, 1]),
          'mean max-count(1.5rs) %.2f' % (w @ S[:, 2]), 'max max-count %d' % S[:, 2].max(), 'weighted P(maxcount>=%d) %.3f' % (int(np.percentile(S[:, 2], 95)), w[S[:, 2] >= np.percentile(S[:, 2], 95)].sum()))
