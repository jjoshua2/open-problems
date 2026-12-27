import numpy as np, itertools, pair, sys, time
from lat import pyro
from fourier import blocks, bloch, assemble
from interp2 import interp
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bk = bloch(blocks(src, (3,3,3)))
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
twists = [(0,0,0),(0.5,0,0),(0.5,0.5,0),(0.5,0.5,0.5)]
Bs = blocks(src, (3,3,3))
for twist in twists:
    Bt = interp(Bk, (3,3,3), (4,4,4), twist)
    herm = max(np.abs(Bt[n] - Bt[n].conj().T).max() for n in itertools.product(range(4), repeat=3))
    F = assemble(Bt, (4,4,4))
    ev = np.linalg.eigvalsh(F)
    tag = ''.join(str(t) for t in twist)
    np.save('f1024_dk_%s.npy' % tag, F)
    B4 = blocks(F, (4,4,4))
    md = 0
    for d in itertools.product(range(4), repeat=3):
        dm = tuple(x if x <= 2 else x-4 for x in d)
        if all(abs(x) <= 1 for x in dm):
            md = max(md, np.abs(B4[d] - Bs[tuple(x % 3 for x in dm)]).max())
    cell = pair.Cell(N, b, 1., F)
    x = cell.start(8, 5)
    t = time.time()
    x, o, a, xs = cell.run(x, pair.HOST, 5, 40, 6, 2, 0, mode=0)
    print('twist', twist, 'herm %.2g' % herm, 'short diff %.3f' % md, 'eig %.3g..%.3g zeros %d' % (ev.min(), ev.max(), int((np.abs(ev)<1e-9).sum())), 'host', pair.mean_se(o[...,0]/N), 'acc %.3f' % a.mean(), 'nan', int(np.isnan(o).sum()), '%.0fs' % (time.time()-t), flush=True)
