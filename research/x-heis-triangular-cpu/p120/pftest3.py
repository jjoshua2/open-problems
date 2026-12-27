import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster
from ansatz import hopping
from coplanar import *
Lx, Ly, bc = 3, 4, 'P'
co, b = cluster(Lx, Ly, bc); N = 12
hop = np.real(hopping(co, b, Lx, Ly, bc, 'pi', 1, -1))
z = np.zeros(N)
P = 0.05 * np.eye(N)
h, D = assemble(N, hop, z, z, z, P)
F, ev = bdg_F(h, None, None, D)
print('antisym', np.max(np.abs(F + F.T)))
up = [2*i for i in range(N)]; dn = [2*i+1 for i in range(N)]
print('F upup max', np.max(np.abs(F[np.ix_(up, up)])))
print('F dndn max', np.max(np.abs(F[np.ix_(dn, dn)])))
print('F updn diag', np.round(np.diag(F[np.ix_(up, dn)]), 4))
print(np.round(F[np.ix_(up, dn)][:4,:4], 3))
