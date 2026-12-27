import numpy as np, sys, json
sys.path.insert(0, 'src')
import pair, second
f = np.load('src/f_triangular_100_O_1_1.npy'); N=100
inst = json.load(open("/workspace/hubbard/qmbl/data/Heisenberg/triangular_100_O.json"))
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
cl = Hm.triangular_cluster('LxL', 10, 'O')
b = [(i, j) for i, j, _ in cl["nn"]]
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
nr = second.near(c, -1)
x = c.start(8, 1)
x, o, a, xs = c.run(x, pair.HOST, 5, 30, 5, 2, 0, mode=0)
print('run', o[...,0].mean()/N, o[0,0])
X = xs.reshape(-1, N)
o2, r, e = c.probe(np.ascontiguousarray(X), pair.HOST)
print('probe col0', o2[:,0].mean()/N, 'col2', o2[:,2].mean()/N)
T = second.table2(c, nr, np.ascontiguousarray(X))
print('table last', T[:, -1, :].mean(0))
print('T0', T[0,-1], 'probe', o2[0])
