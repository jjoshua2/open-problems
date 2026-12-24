import numpy as np, itertools, sys
sys.path.insert(0, '.')
from hub import bonds, adjacency, connected

def basis(n, nf):
    return [sum(1 << s for s in c) for c in itertools.combinations(range(n), nf)]

def build_H(lx, ly, bc, nf, U):
    n = lx * ly; adj = adjacency(n, bonds(lx, ly, bc))
    B = basis(n, nf); idx = {(u, d): a * len(B) + b for a, u in enumerate(B) for b, d in enumerate(B)}
    dim = len(B) ** 2; H = np.zeros((dim, dim)); states = []
    for u in B:
        for d in B:
            k = idx[(u, d)]; states.append((u, d))
            con, diag = connected(u, d, adj, U); H[k, k] += diag
            for (c, me) in con:
                H[idx[c], k] += me
    return H, states
