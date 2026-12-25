"""The spin-1/2 block pair by pair (r = 2): shows that the code stores 2 X {c+, T} for X ({c+, T} + h.c.), so only the Hermitian part of the rest equals H minus the squares. The six listed pairs are not errors: floor() symmetrises."""
import itertools, numpy as np, scipy.sparse as sp, own, fock, proof
r = 2; dim = 4**r
c = fock.modes(2 * r); d = [x.T.tocsr() for x in c]
num = sum(d[i] @ c[i] for i in range(2 * r)).diagonal().round().astype(int)
E = [[d[p] @ c[q] + d[p + r] @ c[q + r] for q in range(r)] for p in range(r)]
tri = np.array(list(itertools.product(range(r), repeat=3)))
A = [[c[a + s] for a in range(r)] + [E[a][b] @ c[g + s] for a, b, g in tri] for s in (0, r)]
names = [(a,) for a in range(r)] + [tuple(map(int, t)) for t in tri]
n = len(names); on = np.nonzero(num == 2)[0]; sub = lambda M: M.tocsr()[on][:, on].toarray()
zero = np.zeros((r, r)); z4 = np.zeros((r,) * 4)
tb = np.array([t for t in tri if t[1] < t[2]])
Zs, Zt, G, F, Y = np.zeros((3, 3)), np.zeros((1, 1)), np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((len(tb),) * 2)
bad = 0
for i in range(n):
    for j in range(i, n):
        X = np.zeros((n, n)); X[i, j] = X[j, i] = 1
        const, k = proof.collect(2, 0., zero, z4, Zs, Zt, G, F, X, Y, half=tri, more=tb)
        O = own.rest(r, 0., zero, z4, Zs, Zt, G, F, X, Y, tri, tb)
        Kf = own.twobody(O, 2)[0]
        R = float(const.x) * sp.identity(dim, format="csr")
        for p, q, a, b in itertools.product(range(r), repeat=4): R = R + k.x[p, q, a, b] * (E[p][q] @ E[a][b] - (E[p][b] if q == a else 0 * E[p][b]))
        S = sum(X[u, v] * (x[u].T @ x[v] + x[v] @ x[u].T) for x in A for u, v in {(i, j), (j, i)}) / 2
        Ro = O.C * sp.identity(dim, format="csr")
        for a in range(O.n):
            for b in range(O.n):
                if Kf[a, b]: Ro = Ro + Kf[a, b] * (d[O.I[a]] @ d[O.J[a]] @ c[O.J[b]] @ c[O.I[b]])
        ea, eo = abs(sub(S) + sub(R)).max(), abs(sub(S) + sub(Ro)).max()
        if max(ea, eo) > 1e-10: bad += 1; print(names[i], names[j], f"author {ea:.3f} own {eo:.3f}") if bad < 14 else 0
print("bad pairs", bad, "of", n * (n + 1) // 2)
