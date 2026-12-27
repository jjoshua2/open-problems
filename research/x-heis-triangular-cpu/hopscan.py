import numpy as np, sys, json
sys.path.insert(0, '.')
import pair
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
name = sys.argv[1]
inst = json.load(open(f'/workspace/hubbard/qmbl/data/Heisenberg/{name}.json'))
L = int(round(inst['n_sites'] ** 0.5)); bc = inst['boundary']
cl = Hm.triangular_cluster('LxL', L, bc)
co = [tuple(c) for c in cl['coords']]
b = [(i, j) for i, j, _ in cl['nn']]
nnn = [(i, j) for i, j, _ in cl['nnn']]
N = len(co)
f0 = np.load(f'f_{name}_1_1.npy')
# reconstruct hopping? use saved projector; instead rebuild from ansatz
from ansatz import hopping, proj_f
h0 = np.real(hopping(co, b, L, L, bc, 'pi', 1, 1))

def meas(f, seed=4):
    c = pair.Cell(N, b, 1.0, np.ascontiguousarray(np.real(f)))
    x = c.start(12, seed)
    x, o, a, xs = c.run(x, pair.HOST, seed + 1, 40, 20, 2, 0, mode=0)
    m, se = pair.mean_se(o[..., 0])
    return m / N, se / N

print('nnn bonds', len(nnn))
for t2 in [0.0, 0.1, -0.1, 0.2, -0.2, 0.4, -0.4]:
    h = h0.copy()
    for i, j in nnn:
        h[i, j] -= t2; h[j, i] -= t2
    f, gap, ev = proj_f(h)
    m, se = meas(f)
    print(name, 't2', t2, 'gap %.3f' % gap, 'E %.6f +- %.6f' % (m, se), flush=True)
