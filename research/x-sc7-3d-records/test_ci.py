import numpy as np, sys, time
from read_dump import read
from expand import expand
import heg
K, occ, V = read(sys.argv[1]); rs = float(sys.argv[2]); thr = float(sys.argv[3])
D, c = expand(K, occ, V[rs], thr); print('dets', len(D), 'norm', (c*c).sum(), flush=True)
st = heg.CI(K, D, c)
rng = np.random.default_rng(1); L, G = heg.box(rs)
x = rng.random((64, 7, 3))*L
t = time.time(); EL, lp, EG, psi = heg.local(st, x, rs); print('eval s', time.time()-t)
print('EL', EL[:5]); print('mean EL/N', EL.mean()/7, 'imag', np.abs(EL.imag).max())
# finite difference laplacian check
h = 1e-5; lap = np.zeros(len(x), complex); p0 = psi
for j in range(7):
    for a in range(3):
        xp = x.copy(); xp[:, j, a] += h; xm = x.copy(); xm[:, j, a] -= h
        lap += (st(xp, G)[0] + st(xm, G)[0] - 2*p0)/h**2
print('lap rel err', np.abs(lap - st(x, G)[2]).max()/np.abs(lap).max())
