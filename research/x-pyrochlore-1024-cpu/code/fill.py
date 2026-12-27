import numpy as np, itertools, pair, time, sys
from lat import pyro
from fourier import blocks
from asm import assemble_real
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bs = blocks(src, (3,3,3))
G = blocks(np.load('f1024_from432.npy'), (4,4,4))
mode = sys.argv[1]
B4 = np.zeros((4,4,4,16,16))
for d in itertools.product(range(4), repeat=3):
    dm = [x if x <= 2 else x-4 for x in d]
    if all(abs(x) <= 1 for x in dm):
        B4[d] = Bs[tuple(x % 3 for x in dm)]
    else:
        # candidate images: for each axis with |dm|=2, the two representatives +2 and -2 map into 3-cell as -1 and +1
        reps = []
        axes = [[x] if abs(x) != 2 else [2, -2] for x in dm]
        for combo in itertools.product(*axes):
            reps.append(tuple(v % 3 for v in combo))
        vals = [Bs[r] for r in reps]
        if mode == 'avg':
            B4[d] = np.mean(vals, axis=0)
        elif mode == 'grow':
            B4[d] = G[d]
        elif mode == 'zero':
            B4[d] = 0
F = assemble_real(B4, (4,4,4))
ev = np.linalg.eigvalsh(F)
print(mode, 'eig %.3g..%.3g zeros %d' % (ev.min(), ev.max(), int((np.abs(ev)<1e-9).sum())), flush=True)
np.save('f1024_fill_%s.npy' % mode, F)
N, b, c = pyro('pyrochlore-cubic', (4,4,4))
cell = pair.Cell(N, b, 1., F)
x = cell.start(8, 5)
t=time.time()
x, o, a, xs = cell.run(x, pair.HOST, 5, 50, 6, 2, 0, mode=0)
print(mode, 'host', pair.mean_se(o[...,0]/N), 'acc %.3f' % a.mean(), 'nan', int(np.isnan(o[...,0]).sum()), '%.0fs' % (time.time()-t), flush=True)
