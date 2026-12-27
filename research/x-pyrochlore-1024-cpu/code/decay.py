import numpy as np, itertools
from lat import pyro
for fn, ext in (('../prior/pyrochlore_cubic3_n432_12.npz',(3,3,3)), ('../prior/sum128.npz',(2,2,2))):
    f = np.load(fn)['f'].astype(float)
    N, b, c = pyro('pyrochlore-cubic', ext)
    L = np.array(ext, float)
    rows = []
    for i in range(N):
        for j in range(N):
            d = c[j]-c[i]
            best = min((np.linalg.norm(d + np.array(k)*L) for k in itertools.product((-1,0,1), repeat=3)))
            rows.append((best, i % 16, j % 16, f[i,j]))
    rows.sort()
    # group by distance
    from collections import defaultdict
    g = defaultdict(list)
    for r, a, bb, v in rows:
        g[round(r,4)].append(v)
    print(fn)
    for r in sorted(g):
        v = np.array(g[r]); print('  r %.4f n %d mean %.4f min %.4f max %.4f rms %.4f' % (r, len(v), v.mean(), v.min(), v.max(), np.sqrt((v*v).mean())))
