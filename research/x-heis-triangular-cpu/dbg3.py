import numpy as np, sys
sys.path.insert(0, 'src')
import pair, second
z = np.load('src/tab_triangular_100_O_11.npz')
X = z['X']; T = z['T']
f = np.load('src/f_triangular_100_O_1_1.npy'); N=100
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
cl = Hm.triangular_cluster('LxL', 10, 'O')
b = [(i, j) for i, j, _ in cl["nn"]]
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
o2, r, e = c.probe(np.ascontiguousarray(X), pair.HOST)
print('probe col2', o2[:,2].mean()/N, 'table', T[:,-1,0].mean()/N)
print('sz', X.sum(1)[:10], 'unique vals', np.unique(X))
print(X.shape)
