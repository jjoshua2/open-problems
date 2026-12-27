import numpy as np, itertools
from lat import pyro
from fourier import blocks
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bs = blocks(src, (3,3,3))
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
for tw in ('000','0.500','0.50.50','0.50.50.5'):
    try: F = np.load('f1024_four_%s.npy' % tw)
    except Exception as e: print(tw, 'missing'); continue
    B4 = blocks(F, (4,4,4))
    # compare blocks whose minimum-image displacement is inside 3x3x3 Wigner-Seitz: |d| <= 1 in each direction
    diffs = []
    for d in itertools.product(range(4), repeat=3):
        dm = tuple(x if x <= 2 else x - 4 for x in d)
        if all(abs(x) <= 1 for x in dm):
            ds = tuple(x % 3 for x in dm)
            diffs.append((d, np.abs(B4[d] - Bs[ds]).max(), np.abs(Bs[ds]).max()))
    print(tw, 'blocks compared', len(diffs), 'max diff', max(x[1] for x in diffs))
    for d, df, mx in diffs[:8]: print('   ', d, 'diff %.4f' % df, 'scale %.4f' % mx)
