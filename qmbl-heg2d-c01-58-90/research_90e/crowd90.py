"""Crowding diagnostics per block for 90e C-01 walks: [min_nn, median_nn, n_elec_nn<5, n_elec_nn<10, npairs<25, periodic_spread] (means over chains)."""
import numpy as np, sys
from common import baseline
n = 90; L = float(baseline(n)[1].A[0, 0])
for d in sys.argv[1:]:
    S = np.load(d + '/samples.npz'); X = S['X']; lp = S['lp_s']
    print('==', d, 'blocks', len(X))
    for b in range(len(X)):
        if (b + 1) % 3 and b + 1 != len(X): continue
        out = []
        for x in X[b]:
            P = x.reshape(n, 2); dd = P[:, None] - P[None]; dd = dd - L * np.round(dd / L); r = np.sqrt((dd ** 2).sum(-1))
            np.fill_diagonal(r, 1e9); mnn = r.min(1)
            z = np.abs(np.exp(2j * np.pi * P / L).mean(0)).mean()
            out.append([mnn.min(), np.median(mnn), (mnn < 5).sum(), (mnn < 10).sum(), (np.triu(r < 25, 1)).sum(), z])
        o = np.mean(out, 0)
        print(b + 1, np.round(o, 3).tolist(), 'mean log|psi| %.2f' % lp[b].mean())
