import numpy as np, itertools
from fourier import blocks, bloch, assemble
from interp2 import interp
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bk = bloch(blocks(src,(3,3,3)))
Bt = interp(Bk,(3,3,3),(6,6,6))
print('herm 6', max(np.abs(Bt[n]-Bt[n].conj().T).max() for n in itertools.product(range(6),repeat=3)))
F6 = assemble(Bt,(6,6,6))
B6 = blocks(F6,(6,6,6)); Bs = blocks(src,(3,3,3))
for d in itertools.product(range(3),repeat=3):
    dd = tuple(2*x for x in d)
    print(d, 'at 2d diff %.3g' % np.abs(B6[dd]-Bs[d]).max(), 'at d diff %.3g' % np.abs(B6[d]-Bs[d]).max())
