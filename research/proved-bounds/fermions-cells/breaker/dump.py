"""Rebuilds a stored certificate with a COPY of the author's relax.py (work/relax.py) that is patched only to say which X, i, r its rows come from,
and writes operators, Z_ij(r), rows as operators and multipliers to a binary file for torus.cpp and a pickle for the other programs.
    python3 dump.py NAME            (writes work/NAME.bin, work/NAME.pkl)"""
import os, sys, json, pickle, time, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); W = HERE + "/work"
src = open(W + "/relax.py").read()
def patch(old, new):
    global src
    assert src.count(old) == 1, old
    src = src.replace(old, new)
patch("        return M[keep]\n", "        self.keeps = getattr(self, 'keeps', []) + [[(a, int(I[i]), int(r[i, 0]), int(r[i, 1])) for i in keep]]\n        return M[keep]\n")
patch("            B += list(total[good])\n", "            B += list(total[good]); self.toG = [to[i] for i in np.nonzero(good)[0]]\n")
patch("            M = M[np.diff(M.indptr) > 0]\n            log(f\"stationarity", "            self.X = which[np.diff(M.indptr) > 0]\n            M = M[np.diff(M.indptr) > 0]\n            log(f\"stationarity")
open(W + "/relax_patched.py", "w").write(src)
sys.path.insert(0, W); sys.path.insert(0, HERE + "/../../fermions-wide/breaker")
import relax_patched; sys.modules["relax"] = relax_patched
import numpy as np, cellproof, proof
from common import *
if __name__ == "__main__":
    name = sys.argv[1]; t = time.time()
    q, P, z, lam = cellproof.load(HERE + f"/../certificates/{name}.npz")
    C = proof.Certificate(q, P, z, lam)
    L = P.blocks[0].side
    N = round(q["density"] * L[0] * L[1]) if L else 0
    print(name, "side", L, "N", N, "value", C.value, "cost", C.cost, [(b.name, b.n, b.dag, b.kept) for b in P.blocks], "own translates", [int((b.own != 0).any(axis=1).sum()) for b in P.blocks],
          "zero signs", [int((b.sign == 0).sum()) for b in P.blocks], f"{time.time()-t:.0f}s", flush=True)
    names = P.words.names()
    nx = len(P.X)
    lin = []                                     # (polynomial with float coefficients, exact)
    o = (0, 0)
    steps = [(1, (1, 0)), (1, (0, 1))]
    lin.append((1.0, bond(o, (1, 0)) + bond(o, (0, 1))))
    if q["tp"]: lin.append((q["tp"], bond(o, (1, 1)) + bond(o, (1, -1))))
    lin.append((float(q["U"]), dbl(o)))
    n = lambda a: [(1, [cr(a, UP), an(a, UP)]), (1, [cr(a, DN), an(a, DN)])]
    wrap = (lambda a: (a[0] % L[0], a[1] % L[1])) if L else (lambda a: a)
    kinds, wide = {}, 0
    first = 1 + (len(P.toG) if L else 0)
    keeps = sum(getattr(P, "keeps", []), [])
    allsites = list(itertools.product(range(L[0]), range(L[1]))) if L else []
    def parts_t(X):                              # [H, X] with every bond of the cell (once) that touches X
        out = []
        S = sorted({wrap((v[0], v[1])) for _, u in X for v in u})
        for St, f in ((NEAR, 1.0), (DIAG, q["tp"])):
            if not f: continue
            B = {tuple(sorted((a, wrap((a[0] + e[0], a[1] + e[1]))))) for a in S for e in St}
            out.append((f, commutator([t_ for a, b in sorted(B) for t_ in bond(a, b)], X)))
        out.append((float(q["U"]), commutator([t_ for a in S for t_ in dbl(a)], X)))
        return out
    for row, l in zip(P.rows, lam):
        row = int(row)
        if row == 0:
            kinds["density"] = kinds.get("density", 0) + 1
            lin.append((-l, n(o))); lin.append((l * q["density"], [(1, [])]))
        elif row < first:
            kinds["number E"] = kinds.get("number E", 0) + 1
            a = P.toG[row - 1]; E = [(1, [cr(o, UP), an(a, UP)]), (1, [cr(o, DN), an(a, DN)])]
            lin.append((-l, [(x * y, u + v) for r in allsites for x, u in n(r) for y, v in E])); lin.append((l * N, E))
        elif row < first + nx:
            kinds["still"] = kinds.get("still", 0) + 1
            X = product(names[P.X[row - first]])
            if not L: wide = max(wide, box(X, NEAR), box(X, DIAG) if q["tp"] else 0)
            for f, p in parts_t(X): lin.append((-l * f, p))
        else:
            a, i, rx, ry = keeps[row - first - nx]; b = P.blocks[a]
            kinds["number " + b.name] = kinds.get("number " + b.name, 0) + 1
            left = [(x, [(p, s, c, 1 - d) for p, s, c, d in reversed(u)]) for x, u in b.polys[i]]
            r = (rx, ry)
            if not b.dag:                        # <O_i' n_d c_r> summed = (N-1) <O_i' c_r>
                lin.append((-l, [(x * y, u + v + [an(r, UP)]) for d in allsites for x, u in left for y, v in n(d)]))
                lin.append((l * (N - 1), [(x, u + [an(r, UP)]) for x, u in left]))
            else:                                # <O_i (n_d c_r)'> summed = <O_i c_r' N>
                lin.append((-l, [(x * y, u + [cr(r, UP)] + v) for d in allsites for x, u in left for y, v in n(d)]))
                lin.append((l * N, [(x, u + [cr(r, UP)]) for x, u in left]))
    print("rows used", kinds, "of", P.B.shape, "largest box of X and one bond:", wide, "sites of largest X box ok", flush=True)
    f = open(f"{W}/{name}.bin", "wb")
    i32 = lambda *v: f.write(np.array(v, np.int32).tobytes())
    f64 = lambda *v: f.write(np.array(v, np.float64).tobytes())
    def poly(p):
        i32(len(p))
        for a, u in p:
            assert int(a) == a
            i32(int(a), len(u))
            if u: i32(*[int(x) for v in u for x in v])
    i32(*(L if L else (0, 0)), len(P.blocks))
    out = dict(q=q, value=C.value, lam=lam, cost=C.cost, L=L, N=N, blocks=[], rows=np.array(P.rows), box=max(max(b.boxes) for b in P.blocks))
    for ib, b in enumerate(P.blocks):
        i32(len(b.polys))
        for p in b.polys: poly(p)
        full = C.full[ib]
        at = {tuple(r): k for k, r in enumerate(b.shifts.tolist())}
        back = np.array([at[tuple((-r) % L if L else -r)] for r in b.shifts])
        asym = abs(full - full[:, :, back].transpose(1, 0, 2)).max(); assert asym == 0, asym
        i, j, k = np.nonzero(full); up = i <= j; i, j, k = i[up], j[up], k[up]
        rec = np.zeros(len(i), dtype=[("a", "<i4", 4), ("z", "<f8")])
        rec["a"] = np.stack([i, j, b.shifts[k, 0], b.shifts[k, 1]], axis=1); rec["z"] = -full[i, j, k] * b.scale[i] * b.scale[j] * np.where(i < j, 2, 1)
        i32(len(i)); f.write(rec.tobytes())
        out["blocks"].append(dict(name=b.name, dag=b.dag, odd=b.odd, ops=b.ops, polys=b.polys, shifts=b.shifts, full=full, scale=b.scale, k=b.k))
        print(b.name, b.n, "operators", len(i), "entries i<=j", flush=True)
    i32(len(lin))
    for c, p in lin: poly(p); f64(c)
    def pairings(pts):
        if not pts: return [[]]
        return [[(pts[0], pts[i])] + a + b for i in range(1, len(pts), 2) for a in pairings(pts[1:i]) for b in pairings(pts[i + 1:])]
    for m in range(6):
        B = pairings(list(range(2 * m))); M_ = np.zeros((len(B), 1 << 2 * m), int)
        for b, pr in enumerate(B):
            for pick in itertools.product((0, 1), repeat=m): M_[b, sum((1 << i if s else 1 << j) for (i, j), s in zip(pr, pick))] = (-1)**sum(pick)
        bal = [((1 << 2 * m) - 1) ^ p for p in (ballots(2 * m) if m else [0])]
        Mi = np.rint(np.linalg.inv(M_[:, bal])).astype(int); assert (M_[:, bal] @ Mi == np.eye(len(B), dtype=int)).all()
        i32(len(B)); f.write(M_.astype(np.int32).tobytes()); f.write(Mi.astype(np.int32).tobytes())
    f.close(); pickle.dump(out, open(f"{W}/{name}.pkl", "wb"), protocol=4)
    print(f"done {time.time()-t:.0f}s")
