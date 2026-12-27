import numpy as np, pair, time
from lat import pyro
F = np.load('f1024_from432.npy')
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
cell = pair.Cell(N, b, 1., F)
x = cell.start(16, 3)
x, o, a, xs = cell.run(x, pair.HOST, 3, 300, 20, 2, 0, mode=0)
print('burn300', pair.mean_se(o[...,0]/N), 'acc', a.mean(), 'chain', np.round(o[...,0].mean(1)/N, 4))
# compare f statistics
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
print('F range', F.min(), F.max(), 'nonzero', np.mean(np.abs(F)>1e-12), 'src nonzero', np.mean(np.abs(src)>1e-12))
print('diag F', np.diag(F)[:5], 'diag src', np.diag(src)[:5])
