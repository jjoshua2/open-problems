import numpy as np, itertools, pair, time
from lat import pyro
from fourier import blocks
from interp3 import interp_real
from asm import assemble_real
src = np.load('../prior/sum128.npz')['f'].astype(float)
Bs = blocks(src, (2,2,2))
B4 = interp_real(Bs, (2,2,2), (4,4,4))
F = assemble_real(B4, (4,4,4))
ev = np.linalg.eigvalsh(F)
print('eig %.3g..%.3g zeros %d' % (ev.min(), ev.max(), int((np.abs(ev)<1e-9).sum())), 'rms', np.sqrt((F**2).mean()), flush=True)
np.save('f1024_from128_rs.npy', F)
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
cell = pair.Cell(N, b, 1., F)
x = cell.start(8, 5)
t=time.time()
x, o, a, xs = cell.run(x, pair.HOST, 5, 60, 8, 2, 0, mode=0)
print('host128 interp', pair.mean_se(o[...,0]/N), 'acc %.3f' % a.mean(), 'nan', int(np.isnan(o[...,0]).sum()), '%.0fs' % (time.time()-t), flush=True)
# also source host already known
