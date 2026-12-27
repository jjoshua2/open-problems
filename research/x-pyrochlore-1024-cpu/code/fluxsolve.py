import numpy as np, itertools
from chiral3 import setup

def geometry(kind, ext):
    N, b, c, adj, mv, tetras, L = setup(kind, ext)
    cents = []
    for t in tetras:
        p = np.array([c[t[0]] + mv(t[0], s) for s in t])
        cents.append(p.mean(0))
    cents = np.array(cents)
    # up tetrahedra: centers with half-integer? classify by coordination of centers: two types
    # Use orientation: sign of det of edge vectors from the lowest site, with consistent images
    kinds = []
    for t in tetras:
        p = np.array([c[t[0]] + mv(t[0], s) for s in t])
        # order vertices by site? use all
        v = np.dot(p[1]-p[0], np.cross(p[2]-p[0], p[3]-p[0]))
        kinds.append(np.sign(v))
    return N, b, c, adj, mv, tetras, L, cents, np.array(kinds)

def faces(t, c, mv):
    p = {s: c[t[0]] + mv(t[0], s) for s in t}
    out = []
    for tri in itertools.combinations(t, 3):
        opp = [s for s in t if s not in tri][0]
        a, bb, d = p[tri[0]], p[tri[1]], p[tri[2]]
        n = np.cross(bb - a, d - a)
        if np.dot(n, (a + bb + d) / 3 - p[opp]) < 0:
            tri = (tri[0], tri[2], tri[1])
        out.append(tri)
    return out

for ext in [(1,1,1),(2,2,2)]:
    N, b, c, adj, mv, tetras, L, cents, kinds = geometry('pyrochlore-cubic', ext)
    print(ext, 'tetras', len(tetras), 'kind counts', {k: int((kinds==k).sum()) for k in np.unique(kinds)})
