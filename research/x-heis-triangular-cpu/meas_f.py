import numpy as np, sys, json, time
sys.path.insert(0, '.')
import pair, second
name = sys.argv[1]; ffile = sys.argv[2]; seed = int(sys.argv[3]); ns = int(sys.argv[4])
f = np.load(ffile)
if ffile.endswith('.npz'): f = f['f']
N = f.shape[0]; L = int(round(N ** 0.5))
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
bc = 'O' if name.endswith('_O') else 'P'
cl = Hm.triangular_cluster('LxL', L, bc)
b = [(i, j) for i, j, _ in cl['nn']]
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f, float))
C = 16
x = c.start(C, seed)
x, o, a, xs = c.run(x, pair.HOST, seed + 3, 80, ns, 3, 0, mode=0)
m, se = pair.mean_se(o[..., 0])
print(name, ffile, 'seed', seed, 'E/site %.6f +- %.6f' % (m / N, se / N), 'acc %.3f' % a.mean(), 'samples', C * ns, flush=True)
if len(sys.argv) > 5:
    X = np.ascontiguousarray(xs.reshape(-1, N))
    nr = second.near(c, -1)
    T = second.table2(c, nr, X)
    np.savez(sys.argv[5], T=T, X=X, C=C, bonds=np.array(b))
    print('saved', sys.argv[5], flush=True)
