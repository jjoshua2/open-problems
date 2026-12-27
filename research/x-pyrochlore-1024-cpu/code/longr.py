import numpy as np, itertools
from fourier import blocks
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bs = blocks(src,(3,3,3))
F = np.load('f1024_rs.npy'); B4 = blocks(F,(4,4,4))
G = np.load('f1024_from432.npy'); G4 = blocks(G,(4,4,4))
print('src rms', np.sqrt((Bs**2).mean()))
for d in itertools.product(range(4), repeat=3):
    dm = tuple(x if x<=2 else x-4 for x in d)
    inside = all(abs(x)<=1 for x in dm)
    print(d, 'inside' if inside else 'outer ', 'rms interp %.3f grow %.3f' % (np.sqrt((B4[d]**2).mean()), np.sqrt((G4[d]**2).mean())), ('src %.3f' % np.sqrt((Bs[tuple(x%3 for x in dm)]**2).mean())) if inside else '')
