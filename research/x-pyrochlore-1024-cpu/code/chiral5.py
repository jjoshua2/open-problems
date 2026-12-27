import numpy as np, itertools
from chiral3 import setup

def tetra_faces(t, c, mv):
    p = {s: c[t[0]] + mv(t[0], s) for s in t}
    cen = np.mean([p[s] for s in t], axis=0)
    faces = []
    for tri in itertools.combinations(t, 3):
        opp = [s for s in t if s not in tri][0]
        a, b, d = [p[s] for s in tri]
        n = np.cross(b - a, d - a)
        if np.dot(n, a - p[opp]) < 0:
            # n points toward opposite? we want outward: from opposite through face
            pass
        # outward if n points away from opposite vertex
        if np.dot(n, (a + b + d) / 3 - p[opp]) < 0:
            tri = (tri[0], tri[2], tri[1])
        faces.append(tri)
    return faces, cen

def build(kind, ext, flux_u, flux_d, signs=(1, 1, 1)):
    N, b, c, adj, mv, tetras, L = setup(kind, ext)
    # classify tetrahedra: up tetrahedra are those whose center... use orientation of outward?
    # Standard: up and down tetrahedra alternate. Classify by the sign of scalar triple product of sorted? 
    # Use: a tetrahedron is 'up' if its vertices, ordered, ...
    # We'll classify by center parity? Let's compute orientation of the tetrahedron using outward.
    info = []
    for t in tetras:
        p = {s: c[t[0]] + mv(t[0], s) for s in t}
        cen = np.mean(list(p.values()), axis=0)
        info.append((t, cen))
    return N, b, c, adj, mv, info, L

N, b, c, adj, mv, info, L = build('pyrochlore-cubic', (1,1,1), 0, 0)
for t, cen in info:
    print(t, np.round(cen, 3))
