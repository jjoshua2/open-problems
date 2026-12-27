import numpy as np, itertools
from fluxsolve import geometry, faces

def color(tetras):
    # tetrahedra sharing a site are opposite type
    site_t = {}
    for k, t in enumerate(tetras):
        for s in t:
            site_t.setdefault(s, []).append(k)
    col = -np.ones(len(tetras), int)
    col[0] = 0
    stack = [0]
    while stack:
        k = stack.pop()
        for s in tetras[k]:
            for m in site_t[s]:
                if m == k: continue
                if col[m] < 0:
                    col[m] = 1 - col[k]; stack.append(m)
                elif col[m] == col[k]:
                    raise RuntimeError('not bipartite')
    return col

def solve(kind, ext, fu, fd, signs=(1,1,1)):
    N, b, c, adj, mv, tetras, L, cents, kinds = geometry(kind, ext)
    col = color(tetras)
    # make color 0 the tetrahedron containing basis... just define up = color 0
    bidx = {frozenset(e): n for n, e in enumerate(b)}
    rows = []; rhs = []
    for k, t in enumerate(tetras):
        target = fu if col[k] == 0 else fd
        for tri in faces(t, c, mv):
            row = np.zeros(len(b))
            for a, d in zip(tri, tri[1:] + tri[:1]):
                e = frozenset((a, d))
                i, j = b[bidx[e]]
                # phase from a to d: if bond stored i->j is i=a, sign +
                row[bidx[e]] += 1 if (a == i and d == j) else -1
            rows.append(row); rhs.append(target)
    A = np.array(rows); y = np.array(rhs)
    # least squares phases
    phi, res, rank, sv = np.linalg.lstsq(A, y, rcond=None)
    err = np.max(np.abs(np.angle(np.exp(1j * (A @ phi - y)))))
    return N, b, phi, err, col

if __name__ == '__main__':
    for ext in [(1,1,1),(2,2,2),(4,4,4)]:
        for name, fu, fd in [('uniform', np.pi/2, np.pi/2), ('staggered', np.pi/2, -np.pi/2), ('zero', 0, 0)]:
            N, b, phi, err, col = solve('pyrochlore-cubic', ext, fu, fd)
            print(ext, name, 'err', err, 'colors', np.bincount(col), flush=True)
