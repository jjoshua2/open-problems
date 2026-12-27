import numpy as np, itertools
from fourier import blocks, assemble
from interp3 import interp_real
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bs = blocks(src,(3,3,3))
B4 = interp_real(Bs,(3,3,3),(4,4,4))
F = assemble(B4,(4,4,4))
print('recompute vs saved', np.abs(F-np.load('f1024_rs.npy')).max())
print('B4 origin rms', np.sqrt((B4[0,0,0]**2).mean()), 'src', np.sqrt((Bs[0,0,0]**2).mean()))
print('F[0:16,0:16] rms', np.sqrt((F[0:16,0:16]**2).mean()))
S = np.load('f1024_rs.npy')
print('saved origin rms', np.sqrt((S[0:16,0:16]**2).mean()), 'saved rms', np.sqrt((S**2).mean()), 'F rms', np.sqrt((F**2).mean()))
