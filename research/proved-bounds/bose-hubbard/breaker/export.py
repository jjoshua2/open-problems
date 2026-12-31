"""Turns the author's stored certificates into neutral data files. The only program here that imports the author's code.

For every cell: the operators as plain lists of (x, y, name), the dense arrays Z[i, j, x, y] (one number for every pair of
operators and every relative position on the torus; 0 where the author has no entry), the coupling between the constant and the
operators, the multipliers, and which operator or Gram entry each multiplier belongs to.

    python3 export.py L8_U16.8 ...
"""
import json, os, sys
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.dont_write_bytecode = True
import relax, operators
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)


def name(A, l):
    if 1 <= l <= A.d**2:
        a, b = divmod(int(l) - 1, A.d)
        return f"E{a}{b}"
    return {A.Q: "Q", A.R: "R", A.B: "B", A.Bd: "Bd"}[int(l)]


for cell in sys.argv[1:]:
    path = f"/tmp/bose_small_{cell}.npz" if cell.startswith("L3") else os.path.join(HERE, "..", "certificates", cell + ".npz")
    data = np.load(path, allow_pickle=False)                          # L3: made by small.py
    meta = json.loads(str(data["meta"]))
    L, U = meta["L"], meta["U"]
    T = operators.build(L, **meta["operators"], log=lambda *a, **k: None)
    A = T.A
    P = relax.Problem(T, U)
    out, info = {}, dict(L=L, U=U, cell=cell, blocks=[], one=None)
    for a, b in enumerate(T.blocks):
        zeta = data[f"z{a}"]
        orbits = len(b.count)
        Z = np.zeros((b.n, b.n, L, L))
        hit = np.zeros((b.n, b.n, L, L), dtype=int)
        r = b.r % L
        np.add.at(hit, (b.i, b.j, r[:, 0], r[:, 1]), 1)
        assert hit.max() == 1
        Z[b.i, b.j, r[:, 0], r[:, 1]] = zeta[b.orbit]
        out[f"Z{a}"], out[f"known{a}"] = Z, hit.astype(bool)
        info["blocks"].append([[[int(p[0]), int(p[1]), name(A, l)] for p, l in o] for o in b.ops])
        if b.one:
            info["one"] = a
            out["corner"] = zeta[orbits:orbits + 1]
            out["side"] = zeta[orbits + 1:][b.classes]
        else:
            assert len(zeta) == orbits
    # which Gram entry each tau belongs to (same selection as in relax.Problem)
    seen, where, scale = set(), [], []
    for a, (b, t) in enumerate(zip(T.blocks, T.tab)):
        t = t[0].copy(); t.sum_duplicates(); t.eliminate_zeros()
        for q in np.nonzero(np.diff(t.indptr) > 1)[0]:
            part = slice(t.indptr[q], t.indptr[q + 1])
            key = t.indices[part].tobytes(), t.data[part].tobytes()
            if key not in seen:
                seen.add(key)
                assert q < len(b.count)
                f = b.first[q]
                where.append([a, int(b.i[f]), int(b.j[f]), int(b.r[f][0] % L), int(b.r[f][1] % L)])
                scale.append(0.3 * b.count[q]**.5)                    # the author multiplies these rows by 0.3 sqrt(orbit size)
    assert len(where) == len(data["tau"])
    out["tau"], out["tau_at"], out["lam"] = data["tau"] * np.array(scale), np.array(where), data["lam"]
    # which equality each lam belongs to
    from relax import STEPS
    low = [A.E(0, 1), A.E(1, 2)]
    X = [((0, 0), A.adjoint[k], d, l) for d in STEPS for k in low for l in low]
    full = (T.eq[0] + U * T.eq[1]).toarray()
    which = [int(np.nonzero((abs(full - row).max(1) < 1e-12))[0][0]) for row in P.B.toarray()]
    info["lam_at"] = ["density" if w == 0 else [name(A, X[w - 1][1]), list(X[w - 1][2]), name(A, X[w - 1][3])] for w in which]
    out["info"] = json.dumps(info)
    np.savez(os.path.join(HERE, "data", cell + ".npz"), **out)
    print(cell, [len(o) for o in info["blocks"]], "lam", info["lam_at"], data["lam"], "tau", len(where), flush=True)
