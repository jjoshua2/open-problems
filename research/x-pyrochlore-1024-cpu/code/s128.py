import numpy as np, pair, time
from lat import pyro
F = np.load('f1024_from128_rs.npy')
ev = np.linalg.eigvalsh(F)
print('eig %.3g..%.3g zeros %d rms %.3f' % (ev.min(), ev.max(), int((np.abs(ev)<1e-9).sum()), np.sqrt((F**2).mean())), flush=True)
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
cell = pair.Cell(N, b, 1., F)
x = cell.start(8, 5)
t=time.time()
x, o, a, xs = cell.run(x, pair.HOST, 5, 50, 6, 2, 0, mode=0)
print('from128 interp host', pair.mean_se(o[...,0]/N), 'acc %.3f' % a.mean(), 'nan', int(np.isnan(o[...,0]).sum()), '%.0fs' % (time.time()-t), flush=True)
