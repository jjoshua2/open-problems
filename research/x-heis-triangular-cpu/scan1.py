import numpy as np, sys, json, time
sys.path.insert(0, 'src')
import pair, second
name = sys.argv[1]; seed = int(sys.argv[2]); ns = int(sys.argv[3])
f = np.load(f'src/f_{name}_1_1.npy')
N = f.shape[0]
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
inst = json.load(open(f"/workspace/hubbard/qmbl/data/Heisenberg/{name}.json"))
kind, size = I.triangular_dims(inst)
cl = Hm.triangular_cluster(kind, size, inst["boundary"])
b = [(i, j) for i, j, _ in cl["nn"]]
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
nr = second.near(c, -1)
C = 16
x = c.start(C, seed)
x, o, a, xs = c.run(x, pair.HOST, seed + 3, 40, 1, 1, 0, mode=0)
# sample dressed? use table on base samples and reweight, plus direct
t0 = time.time()
x, o, a, xs = second.run2(c, nr, x, [0, 0, 1e9, 2, 0], seed + 9, 20, ns, 2, 1)
print('base-sampled run2 cols', o.shape, 'time', round(time.time()-t0, 1))
X = xs.reshape(-1, N)
T = second.table2(c, nr, np.ascontiguousarray(X))
print('table', T.shape)
np.savez(f'src/tab_{name}_{seed}.npz', T=T, X=X, C=C)
Eb = T[:, -1, 0]
print('base E/site %.6f' % (Eb.mean() / N))
