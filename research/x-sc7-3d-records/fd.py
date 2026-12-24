import numpy as np, sys
from read_dump import read
from expand import expand
import heg
K, occ, V = read('d6.bin'); rs=10.0
D, c = expand(K, occ, V[rs], 1e-3); st = heg.CI(K, D, c)
rng = np.random.default_rng(1); L, G = heg.box(rs); x = rng.random((16, 7, 3))*L
p0 = st(x, G)[0]; la = st(x, G)[2]
for h in (1e-3, 1e-4, 3e-4):
    lap = np.zeros(len(x), complex)
    for j in range(7):
        for a in range(3):
            xp = x.copy(); xp[:, j, a] += h; xm = x.copy(); xm[:, j, a] -= h
            lap += (st(xp, G)[0] + st(xm, G)[0] - 2*p0)/h**2
    print(h, np.abs(lap - la)/np.abs(la))
