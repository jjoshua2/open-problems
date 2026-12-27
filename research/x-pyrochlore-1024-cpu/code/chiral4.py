import numpy as np, itertools
from chiral3 import setup
N, b, c, adj, mv, tetras, L = setup('pyrochlore-cubic', (1,1,1))
print('N', N, 'tetras', len(tetras))
# positions of tetrahedron vertices in a common image
def pts(t):
    return np.array([c[t[0]] + mv(t[0], s) for s in t])
for t in tetras:
    p = pts(t)
    cen = p.mean(0)
    print(t, np.round(cen, 3))
