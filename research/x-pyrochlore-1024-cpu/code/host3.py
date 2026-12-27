import numpy as np, itertools, pair, time
from lat import pyro
from fourier import blocks
from asm import assemble_real as assemble
from interp3 import interp_real
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bs = blocks(src, (3,3,3))
B4 = interp_real(Bs, (3,3,3), (4,4,4))
md = 0
for d in itertools.product(range(4), repeat=3):
    dm = tuple(x if x <= 2 else x-4 for x in d)
    if all(abs(x) <= 1 for x in dm):
        md = max(md, np.abs(B4[d] - Bs[tuple(x % 3 for x in dm)]).max())
print('short diff', md, flush=True)
F = assemble(B4, (4,4,4))
F = (F+F.T)/2
ev = np.linalg.eigvalsh(F)
print('eig %.3g..%.3g zeros %d sym %g' % (ev.min(), ev.max(), int((np.abs(ev)<1e-9).sum()), np.abs(F-F.T).max()), flush=True)
np.save('f1024_rs.npy', F)
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
cell = pair.Cell(N, b, 1., F)
x = cell.start(8, 5)
t = time.time()
x, o, a, xs = cell.run(x, pair.HOST, 5, 60, 8, 2, 0, mode=0)
print('host', pair.mean_se(o[...,0]/N), 'acc %.3f' % a.mean(), 'nan', int(np.isnan(o[...,0]).sum()), '%.0fs' % (time.time()-t), flush=True)
np.save('host_rs_x.npy', x)
