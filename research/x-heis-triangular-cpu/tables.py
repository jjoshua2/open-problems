import numpy as np, sys, json, time
sys.path.insert(0, 'src')
import pair, second
name = sys.argv[1]; seed = int(sys.argv[2]); ns = int(sys.argv[3]); C = int(sys.argv[4]) if len(sys.argv) > 4 else 16
f = np.load(f'src/f_{name}_1_1.npy'); N = f.shape[0]
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
inst = json.load(open(f"/workspace/hubbard/qmbl/data/Heisenberg/{name}.json"))
kind, size = I.triangular_dims(inst)
cl = Hm.triangular_cluster(kind, size, inst["boundary"])
b = [(i, j) for i, j, _ in cl["nn"]]
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
nr = second.near(c, -1)
x = c.start(C, seed)
x, o, a, xs = c.run(x, pair.HOST, seed + 3, 60, ns, 3, 0, mode=0)
X = np.ascontiguousarray(xs.reshape(-1, N))
t0 = time.time()
T = second.table2(c, nr, X)
np.savez(f'src/tab_{name}_{seed}.npz', T=T, X=X, C=C, bonds=np.array(b))
print(name, seed, 'samples', len(X), 'base E/site %.6f +- %.6f' % tuple(v / N for v in pair.mean_se(o[..., 0])), 'acc %.3f' % a.mean(), 'table s', round(time.time() - t0, 1), flush=True)
