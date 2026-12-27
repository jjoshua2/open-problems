import numpy as np, time
from growfast import grow
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
t=time.time()
F = grow(src, 'pyrochlore-cubic', (3,3,3), (3,3,3), (1,1,1))
print('self diff', np.abs(F-src).max(), time.time()-t)
