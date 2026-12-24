import numpy as np
for s, fn in [(5, '../out/rw_square_58_P_29_29_5_snap.npz'), (50, '../out/rw_square_58_P_29_29_50.npz')]:
    z = np.load(fn)
    rat = z['ssw'] * z['s0'][:, None] * np.exp(z['lsw'] - z['l0'][:, None])
    s2 = 29 - rat.sum(1)
    print(s, 'x', z['x'][0, :4], 'med|rat|', np.median(np.abs(rat)), 's2 mean', s2.mean(), 'med', np.median(s2), 'lsw-l0 med', np.median(z['lsw'] - z['l0'][:, None]))
    print('  ssw uniq', np.unique(z['ssw'])[:5], 's0', np.unique(z['s0'])[:5], 'l0', z['l0'][:3], 'lsw', z['lsw'][0, :3])
for s in [5, 50]:
    z = np.load(f'../banks/square_58_P_29_29_{s}.npz'); print('bank', s, z['x'].reshape(-1, 58, 2)[0, 0], z['l'][0, 0])
