"""Size of the overlap terms X(R) - X(Q) in single orientations: they vanish only in the mean over all of them."""
import numpy as np
import refeval as r, states as s
for name, cell, u, d in (("small/tj5", s.Cell((3, 1), (-1, 3), 1, -1), 4, 3), ("small/U8_5", s.Cell((3, 1), (-1, 3), -1, 1), 3, 2), ("tj04_box8", s.Cell((5, 0), (0, 6), 1, -1), 29, 1), ("tj04", s.Cell((8, 0), (0, 8), 1, -1), 62, 1)):
    c = r.read(name); P, b, n = c["P"], c["b"], len(c["P"]); kind, *par = c["model"]; sp = s.Space(cell.V, b, u, d); H = s.hamiltonian(cell, sp, (kind, *[float(r.Fr(x)) for x in par]))
    odd = ((r.UPS[sp.D] + r.DNS[sp.D]) % 2).astype(np.int64); cums = odd, np.cumsum(odd, 1) - odd; ix = {p: i for i, p in enumerate(P)}; v = s.ground(3)(sp, H)[1][1]; val = []
    parts = [(r.Part(X, len(R), b), [ix[p] for p in R], [ix[p] for p in Q]) for X, (R, Q) in zip(c["X"], c["overlaps"])]; r.Part.store.clear(); W = {}
    for O in s.OPS:
        for t in cell.sites:
            fr = [cell.site((O[0][0] * x + O[0][1] * y + t[0], O[1][0] * x + O[1][1] * y + t[1])) for x, y in P]; m = s.marginal(sp, v, [f[0] for f in fr], [f[1] for f in fr], cums).tocsr(); e = 0.
            for uu in range(min(u, n) + 1):
                for dd in range(min(d, n) + 1):
                    if b == 3 and uu + dd > n: continue
                    cf = r.Conf(n, b, uu, dd); x = m[cf.key][:, cf.key]
                    if x.nnz == 0 or x.diagonal().sum() < 1e-13: continue
                    if (uu, dd) not in W:
                        w, I = np.zeros((len(cf.D),) * 2), np.eye(len(cf.D))
                        for X, R, Q in parts: X.apply(I, cf, R, w, 1.); X.apply(I, cf, Q, w, -1.)
                        W[uu, dd] = w
                    e += float((x.multiply(W[uu, dd])).sum())
            val.append(e)
    print(f"{name} on {cell.V} sites, {u}+{d} electrons, ground state: single orientations {min(val):+.4f} to {max(val):+.4f}, mean {np.mean(val):+.1e}", flush=True)
