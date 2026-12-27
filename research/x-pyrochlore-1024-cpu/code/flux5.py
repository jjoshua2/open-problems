import numpy as np, itertools
from fluxsolve import geometry, faces
from flux2 import color
N, b, c, adj, mv, tetras, L, cents, kinds = geometry('pyrochlore-cubic', (1,1,1))
col = color(tetras)
bidx = {frozenset(e): n for n, e in enumerate(b)}
for k,t in enumerate(tetras):
    acc = np.zeros(len(b))
    for tri in faces(t, c, mv):
        for a,d in zip(tri, tri[1:]+tri[:1]):
            e=frozenset((a,d)); i,j=b[bidx[e]]
            acc[bidx[e]] += 1 if (a==i and d==j) else -1
    print(k, col[k], 'sum coeffs nonzero', np.count_nonzero(np.abs(acc)>1e-9), 'max', np.abs(acc).max())
