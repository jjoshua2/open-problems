import numpy as np
from fourier import blocks, bloch, assemble, interp_k
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bk = bloch(blocks(src, (3,3,3)))
Bt = interp_k(Bk, (3,3,3), (3,3,3))
F = assemble(Bt, (3,3,3))
print('self interp diff', np.abs(F-src).max())
Bt = interp_k(Bk, (3,3,3), (6,6,6))
F6 = assemble(Bt, (6,6,6))
from fourier import blocks as bl
B6 = bl(F6, (6,6,6))
Bs = blocks(src, (3,3,3))
import itertools
for d in itertools.product(range(3), repeat=3):
    print(d, 'diff', np.abs(B6[tuple(2*x for x in d)] - Bs[d]).max() if False else '')
# compare displacement d on 6 grid vs source d
for d in [(0,0,0),(0,0,1),(0,1,1),(1,1,1),(0,0,2)]:
    print(d, np.abs(B6[d]-Bs[d]).max(), np.abs(B6[tuple((2*x)%6 for x in d)] - Bs[d]).max())
