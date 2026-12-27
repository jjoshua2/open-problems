import numpy as np, pair, time
from lat import pyro
from growfast import grow
t0=time.time()
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
F = grow(src, 'pyrochlore-cubic', (3,3,3), (4,4,4), (1,1,1))
np.save('f1024_from432.npy', F)
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
cell = pair.Cell(N, b, 1., F)
x = cell.start(16, 1)
x, o, a, xs = cell.run(x, pair.HOST, 1, 40, 10, 2, 0, mode=0)
print('1024 host from 432', pair.mean_se(o[...,0]/N), 'acc', a.mean(), time.time()-t0, flush=True)
# check source itself
N3, b3, c3 = pyro('pyrochlore-cubic', (3,3,3))
c3c = pair.Cell(N3, b3, 1., src)
x = c3c.start(16, 1)
x, o, a, xs = c3c.run(x, pair.HOST, 1, 40, 10, 2, 0, mode=0)
print('432 host', pair.mean_se(o[...,0]/N3), time.time()-t0, flush=True)
