import numpy as np, itertools, pair, sys, time
from lat import pyro
from fourier import blocks, bloch, assemble, interp_k
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bk = bloch(blocks(src, (3,3,3)))
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
burn = int(sys.argv[1]) if len(sys.argv) > 1 else 80
for twist in [(0,0,0),(0.5,0,0),(0.5,0.5,0),(0.5,0.5,0.5)]:
    Bt = interp_k(Bk, (3,3,3), (4,4,4), twist)
    herm = max(np.abs(Bt[n] - Bt[n].conj().T).max() for n in itertools.product(range(4), repeat=3))
    F = assemble(Bt, (4,4,4))
    ev = np.linalg.eigvalsh(F)
    np.save('f1024_four_%s.npy' % ''.join(str(t) for t in twist), F)
    cell = pair.Cell(N, b, 1., F)
    x = cell.start(16, 5)
    t = time.time()
    x, o, a, xs = cell.run(x, pair.HOST, 5, burn, 10, 2, 0, mode=0)
    print('twist', twist, 'herm %.2g' % herm, 'eig min %.3g max %.3g zeros %d' % (ev.min(), ev.max(), int((np.abs(ev)<1e-9).sum())), 'host', pair.mean_se(o[...,0]/N), 'acc %.3f' % a.mean(), '%.0fs' % (time.time()-t), flush=True)
