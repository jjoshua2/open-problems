"""Does the benchmark's energy belong to H = -sum_<ij>(b_i'b_j + h.c.) + (U/2) sum n(n-1), per site, each bond once?
Linked-cluster sum over all connected sets of up to 4 bonds of the square lattice, one boson per site (Mott side), exact small clusters."""
import itertools
import numpy as np

GRAPHS = dict(bond=[(0, 1)], path2=[(0, 1), (1, 2)], path3=[(0, 1), (1, 2), (2, 3)], star3=[(0, 1), (0, 2), (0, 3)], path4=[(0, 1), (1, 2), (2, 3), (3, 4)],
              star4=[(0, 1), (0, 2), (0, 3), (0, 4)], chair=[(0, 1), (0, 2), (0, 3), (3, 4)], square=[(0, 1), (1, 2), (2, 3), (3, 0)])
COUNT = dict(bond=2, path2=6, path3=18, star3=4, path4=50, star4=1, chair=36, square=1)          # per site; 2, 6, 22, 88 bond animals
INSIDE = dict(bond={}, path2=dict(bond=2), path3=dict(bond=3, path2=2), star3=dict(bond=3, path2=3), path4=dict(bond=4, path2=3, path3=2),
              star4=dict(bond=4, path2=6, star3=4), chair=dict(bond=4, path2=4, path3=2, star3=1), square=dict(bond=4, path2=4, path3=4))


def ground(bonds, U):
    s = 1 + max(max(b) for b in bonds)
    basis = [o for o in itertools.product(range(s + 1), repeat=s) if sum(o) == s]
    at = {o: i for i, o in enumerate(basis)}
    H = np.diag([U / 2 * sum(n * (n - 1) for n in o) for o in basis])
    for o in basis:
        for i, j in bonds:
            for p, q in ((i, j), (j, i)):
                if o[q]:
                    new = list(o); new[p] += 1; new[q] -= 1
                    H[at[tuple(new)], at[o]] -= np.sqrt(o[q] * (o[p] + 1))
    return np.linalg.eigvalsh(H)[0]


for U, best in ((17, -0.53804), (20, -0.43329), (16.8, -0.54182)):
    W, total, order = {}, 0.0, {}
    for g, bonds in GRAPHS.items():
        W[g] = ground(bonds, U) - sum(c * W[k] for k, c in INSIDE[g].items())
        order[len(bonds)] = order.get(len(bonds), 0) + COUNT[g] * W[g]
    print(f"U={U}: sums up to 1, 2, 3, 4 bonds {np.round(np.cumsum(list(order.values())), 5)}, benchmark {best}")
