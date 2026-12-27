import numpy as np, itertools, sys, pair
from lat import pyro
def setup(kind, ext):
    N, b, c = pyro(kind, ext)
    vecs = {'pyrochlore-cubic': np.eye(3), 'pyrochlore': np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]])}[kind]
    L = np.array(ext, float) * vecs
    adj = [set() for _ in range(N)]
    for i, j in b:
        adj[i].add(j); adj[j].add(i)
    def mv(i, j):
        d = c[j] - c[i]; best = d
        for k in itertools.product((-1, 0, 1), repeat=3):
            dd = d + np.array(k) @ L
            if np.linalg.norm(dd) < np.linalg.norm(best) - 1e-9: best = dd
        return best
    tetras = set()
    for i, j in b:
        common = adj[i] & adj[j]
        for k, l in itertools.combinations(sorted(common), 2):
            if l in adj[k]:
                tetras.add(tuple(sorted((i, j, k, l))))
    return N, b, c, adj, mv, sorted(tetras), L
def triangles_of(t, adj):
    out = []
    for tri in itertools.combinations(t, 3):
        out.append(tri)
    return out
if __name__ == '__main__':
    N, b, c, adj, mv, tetras, L = setup('pyrochlore-cubic', (2, 2, 2))
    print('tetras', len(tetras), 'sizes', set(len(t) for t in tetras))
    # classify up/down by orientation volume
    vols = []
    for t in tetras:
        p = [c[t[0]] + mv(t[0], s) for s in t]
        v = np.dot(p[1]-p[0], np.cross(p[2]-p[0], p[3]-p[0]))
        vols.append(v)
    print('vol signs', np.unique(np.sign(np.round(vols, 6)), return_counts=True))
