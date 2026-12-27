import numpy as np, sys, json
sys.path.insert(0, 'src')
import pair
from ansatz import hopping, proj_f
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm

def edge_dist(co, L):
    d = []
    for x, y in co:
        d.append(min(x, y, L - 1 - x, L - 1 - y, x - y + (L - 1) if False else min(x, y)))
    return np.array(d)

name = sys.argv[1]
fbase = None
inst = json.load(open(f'/workspace/hubbard/qmbl/data/Heisenberg/{name}.json'))
L = int(round(inst['n_sites'] ** 0.5))
cl = Hm.triangular_cluster('LxL', L, 'O')
co = [tuple(c) for c in cl['coords']]
b = [(i, j) for i, j, _ in cl['nn']]
N = len(co)
# distance to nearest boundary in triangular rhombus: min over edges x=0, y=0, x=L-1, y=L-1, and diagonals? rhombus edges are x=0, x=L-1, y=0, y=L-1
ed = np.array([min(x, y, L - 1 - x, L - 1 - y) for x, y in co])
h0 = np.real(hopping(co, b, L, L, 'O', 'pi', 1, 1))
sub = np.array([(x + 2 * y) % 3 for x, y in co])

def measure(f, seed=3):
    c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
    x = c.start(16, seed)
    x, o, a, xs = c.run(x, pair.HOST, seed + 3, 40, 25, 2, 0, mode=0)
    m, se = pair.mean_se(o[..., 0])
    return m / N, se / N

for mu_edge in [0.0, 0.3, -0.3, 0.8, -0.8, 1.5, -1.5]:
    h = h0.copy()
    # chemical potential on boundary sites
    for i in range(N):
        if ed[i] == 0:
            h[i, i] += mu_edge
    f, gap, ev = proj_f(h)
    m, se = measure(np.real(f))
    print(name, 'mu_edge', mu_edge, 'gap %.3f' % gap, 'E %.6f +- %.6f' % (m, se), flush=True)
for hs in [0.2, 0.5, 1.0]:
    h = h0.copy()
    # staggered? 120 not diagonal. use sublattice potential
    for i in range(N):
        h[i, i] += hs * (sub[i] == 0) - 0.5 * hs * (sub[i] != 0)
    f, gap, ev = proj_f(h)
    m, se = measure(np.real(f))
    print(name, 'sublattice field', hs, 'gap %.3f' % gap, 'E %.6f +- %.6f' % (m, se), flush=True)
