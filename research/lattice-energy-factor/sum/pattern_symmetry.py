"""Symmetry of the hexagon bond pattern: all lattice maps that send strong bonds to strong bonds, and the classes of site pairs they leave."""
import itertools, numpy as np, wide
def strong(B, ch): return {frozenset((q[i], q[j])) for t, q in enumerate(B.tet) for i, j in wide.PAIRS[ch[t]]}
def maps(B, S):
    out = []; nn = {frozenset(b) for b in B.b}
    for p in itertools.permutations(range(3)):
        for s in itertools.product((1, -1), repeat=3):
            R = np.zeros((3, 3)); R[range(3), p] = s; Q = B.pos @ R.T
            for j in range(B.N):
                P = Q + B.pos[j] - Q[0]; m = [B.ix.get(B.key(v)) for v in P[:8]]
                if None in m: continue
                m = [B.ix.get(B.key(v)) for v in P]
                if None in m or len(set(m)) < B.N: continue
                if all(frozenset(m[a] for a in b) in S for b in S): out.append(tuple(m))
    return out
def classes(B, G):
    code = np.full((B.N, B.N), B.N**2)
    for g in G: p = np.array(g); code = np.minimum(code, p[:, None] * B.N + p[None]); code = np.minimum(code, p[None] * B.N + p[:, None])
    return np.unique(code, return_inverse=True)[1].reshape(B.N, B.N).astype(np.int32)
if __name__ == "__main__":
    B = wide.Box("c2x2x2"); S = strong(B, B.pattern()); G = maps(B, S); cls = classes(B, G); print(len(G), "maps;", cls.max() + 1, "classes of pairs in all")
    b = {}
    for i, j in B.b: b.setdefault(cls[i, j], []).append(frozenset((i, j)))
    for k, v in b.items(): print("bond class", k, "size", len(v), "strong" if v[0] in S else "weak", "on the strong kind of tetrahedron" if len({x // 4 for x in v[0]}) == 2 else "on the other kind")
    orb = {min(g[i] for g in G) for i in range(B.N)}; print("inequivalent sites", len(orb))
