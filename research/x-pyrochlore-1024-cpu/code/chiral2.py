import numpy as np, itertools, sys
from lat import pyro
kind, ext = sys.argv[1], tuple(map(int, sys.argv[2].split('x')))
N, b, c = pyro(kind, ext)
vecs = {'pyrochlore-cubic': np.eye(3), 'pyrochlore': np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]])}[kind]
L = np.array(ext) * vecs
def mv(i, j):
    d = c[j]-c[i]; best = d
    for k in itertools.product((-1,0,1), repeat=3):
        dd = d + np.array(k) @ L
        if np.linalg.norm(dd) < np.linalg.norm(best)-1e-9: best = dd
    return best
nb = len(c) // np.prod(ext)
adj = {i: set() for i in range(N)}
for i, j in b:
    adj[i].add(j); adj[j].add(i)
# triangles
tri = []
for i, j in b:
    for k in adj[i] & adj[j]:
        if k > j:
            tri.append((i, j, k))
print('N', N, 'bonds', len(b), 'triangles', len(tri), 'basis', nb)
# tetrahedra: groups of 4 mutual neighbors
