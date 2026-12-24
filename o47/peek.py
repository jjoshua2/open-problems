import numpy as np, sys
sys.path.insert(0, '.')
from o47_analyze import *
for d in sys.argv[1:]:
    S, dg, acc, nb = load_run(d, 's2')
    n = S['shape'].shape[0]
    print(d, 'scored records', n, 'blocks', nb)
    corr = S['shape'][..., 0]
    D = {k: ((S[k][..., 0] - corr).ravel(), S[k][..., 1].ravel()) for k in ['base','shape','shape_dual','eb','eb_dual','shape_solo']}
    lp = S['logshape']
    print('  logshape per scored record mean', np.round(lp.mean(1), 1))
    # burn: drop first half of scored records
    for burn in [n // 3, n // 2]:
        idx = np.zeros(S['shape'].shape[:2], bool); idx[burn:] = True; idx = idx.ravel()
        row = []
        for a, b in CONTRASTS:
            row.append(f'{a}-{b}: {saving(D, a, b, idx):+.3f}')
        print('  burn', burn, ' | '.join(row))
        for k in ['base','shape','shape_dual','eb']:
            m, w = wmean(D[k][0][idx], D[k][1][idx]); print('    E', k, round(m, 2), 'ess', round(ess(w), 3))
