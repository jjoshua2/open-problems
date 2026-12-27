import numpy as np, itertools
from fluxsolve import geometry, faces
from flux2 import color
N, b, c, adj, mv, tetras, L, cents, kinds = geometry('pyrochlore-cubic', (1,1,1))
col = color(tetras)
bidx = {frozenset(e): n for n, e in enumerate(b)}
rows=[]; rhs=[]; meta=[]
for k, t in enumerate(tetras):
    target = np.pi/2
    for tri in faces(t, c, mv):
        row = np.zeros(len(b))
        for a, d in zip(tri, tri[1:] + tri[:1]):
            e = frozenset((a, d)); i, j = b[bidx[e]]
            row[bidx[e]] += 1 if (a == i and d == j) else -1
        rows.append(row); rhs.append(target); meta.append((k, col[k], tri))
A=np.array(rows); y=np.array(rhs)
phi, *_ = np.linalg.lstsq(A, y, rcond=None)
r = np.angle(np.exp(1j*(A@phi - y)))
for m, rr in zip(meta, r):
    print(m, round(rr,3))
print('rank', np.linalg.matrix_rank(A), 'nb', len(b), 'faces', len(rows))
