import numpy as np, sys
sys.path.insert(0, 'src')
import pair
f = np.load('src/f_triangular_100_O_1_1.npy')
print(f.shape, np.abs(f).max(), np.trace(f))
import json
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
inst = json.load(open("/workspace/hubbard/qmbl/data/Heisenberg/triangular_100_O.json"))
kind, size = I.triangular_dims(inst)
cl = Hm.triangular_cluster(kind, size, inst["boundary"])
b = [(i, j) for i, j, _ in cl["nn"]]
c = pair.Cell(100, b, 1.0, np.ascontiguousarray(f))
x = c.start(4, 3)
print(x[0][:20], x[0].sum())
x, o, a, xs = c.run(x, pair.HOST, 5, 5, 3, 1, 0, mode=0)
print(o)
print(a)
o2, r, e = c.probe(x, pair.HOST)
print(o2)
