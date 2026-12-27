import numpy as np, sys, pair, cells, jastrow, jtwo, scipy.linalg as sl
samp = sys.argv[1]; out = sys.argv[2]; nmax = int(sys.argv[3])
zs = np.load(samp); X = np.ascontiguousarray(zs['X'][:nmax], np.int32); v = zs['v']
z = np.load('/workspace/x_j1j2_open144_p400/runs/fitO_a.npz')
L,M,b,J = cells.cell('sqo-12x12-0.3'); N=L*M
c = pair.Cell(N, b, J, z['f'])
V, lab = jastrow.pair_classes(12)
EL, W = jtwo.table(c, X, V, v)
np.savez(out, EL=EL, W=W, X=X, v=v)
m = EL.mean(); w = np.median(W)
u = EL - m; vv = W - w
# basis 1, u, vv+u^2 ; local energy of factor needs dressed local energy, approximate by reweight? 
# Use generalized eigenvalue with H acting on the factor. Need local energy of each basis function.
print('n', len(X), 'host/site', EL.mean()/N, 'saved', out, flush=True)
