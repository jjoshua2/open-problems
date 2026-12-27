import numpy as np, sys, json
sys.path.insert(0, 'src')
import pair
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
from ansatz import hopping, proj_f
name = sys.argv[1]
inst = json.load(open(f"/workspace/hubbard/qmbl/data/Heisenberg/{name}.json"))
kind, size = I.triangular_dims(inst)
cl = Hm.triangular_cluster(kind, size, inst["boundary"])
co = [tuple(c) for c in cl["coords"]]; b = [(i, j) for i, j, _ in cl["nn"]]
N = len(co)
L = size
for gauge in ['pi']:
  for ax, ay in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
    f, gap, ev = proj_f(hopping(co, b, L, L, inst['boundary'], gauge, ax, ay))
    f = np.real(f)
    c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
    x = c.start(16, 3)
    x, o, a, xs = c.run(x, pair.HOST, 5, 30, 30, 2, 0, mode=0)
    m, se = pair.mean_se(o[..., 0])
    print(name, gauge, ax, ay, 'gap %.4f' % gap, 'E/site %.6f +- %.6f' % (m / N, se / N), 'acc %.3f' % a.mean(), flush=True)
    np.save(f'src/f_{name}_{ax}_{ay}.npy', f)
