import sys, json, numpy as np
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
from qrec_verify.hamiltonians import frustrated_cluster
c = frustrated_cluster('honeycomb', (7, 7))
pos = np.array(c['coords']); nn = [(i, j) for i, j, _ in c['nn']]
N = len(pos); print('N', N, 'bonds', len(nn), 'basis', c['n_basis'])
# sublattice by basis index
sub = np.array([k % 2 for k in range(N)])
bad = [(i, j) for i, j in nn if sub[i] == sub[j]]
print('bonds within same basis parity:', len(bad))
np.savez('geom.npz', pos=pos, nn=np.array(nn), sub=sub)
