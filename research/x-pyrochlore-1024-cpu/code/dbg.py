import numpy as np, pair
from lat import pyro
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
for fn in ('f1024_tile128.npy','f1024_tile432.npy','f1024_from432.npy'):
    F = np.load(fn)
    cell = pair.Cell(N, b, 1., F)
    x = cell.start(4, 7)
    o, r, e = cell.probe(x, pair.HOST)
    print(fn, 'probe EL', o[:,0], 'e', e)
    ev = np.linalg.eigvalsh(F)
    print('  eig range', ev.min(), ev.max(), 'rank', np.linalg.matrix_rank(F, 1e-8))
    # det of D
    for k in range(2):
        up = np.nonzero(x[k]>0)[0]; dn = np.nonzero(x[k]<0)[0]
        D = F[np.ix_(up, dn)]
        s = np.linalg.svd(D, compute_uv=False)
        print('  D sv min', s.min(), 'max', s.max(), 'cond', s.max()/s.min())
